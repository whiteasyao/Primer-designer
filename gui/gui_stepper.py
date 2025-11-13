from __future__ import annotations
from pathlib import Path
import subprocess, threading, yaml, sys, re, shutil, os, signal, time
from PyQt6.QtWidgets import (
    QApplication, QWidget, QStackedWidget, QVBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QTextEdit, QFileDialog, QSpinBox, QMessageBox, QHBoxLayout, QLabel,
    QComboBox, QCheckBox, QRadioButton, QButtonGroup, QListWidget, QGroupBox)
from PyQt6.QtCore import pyqtSignal, QObject, Qt

ROOT       = Path(__file__).resolve().parents[1]
CONFIG_YML = ROOT / "config.yaml"
THREADS    = 8

# -------- 新增：可中断运行管理器 --------
class RunManager(QObject):
    finished = pyqtSignal(int)  # 退出码
    line     = pyqtSignal(str)  # 实时输出行

    def __init__(self, workdir: str = "."):
        super().__init__()
        self.workdir = workdir
        self._proc: subprocess.Popen | None = None
        self._reader: threading.Thread | None = None

    def is_running(self) -> bool:
        return self._proc is not None and self._proc.poll() is None

    def start(self, cmd: list[str], env: dict | None = None):
        self.stop(grace=0)  # 保险：先清掉遗留
        def preexec():
            # POSIX: 新建进程组，便于整组发送信号
            os.setsid()
        self._proc = subprocess.Popen(
            cmd,
            cwd=self.workdir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            bufsize=1,
            text=True,
            env=env,
            preexec_fn=preexec if os.name != "nt" else None,
            creationflags=(subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0),
        )

        def _pump():
            assert self._proc is not None and self._proc.stdout is not None
            for ln in self._proc.stdout:
                self.line.emit(ln.rstrip("\n"))
            rc = self._proc.wait()
            self._proc = None
            self.finished.emit(rc)

        self._reader = threading.Thread(target=_pump, daemon=True)
        self._reader.start()

    def stop(self, grace: float = 8.0):
        if not self.is_running():
            return
        try:
            if os.name == "nt":
                # Windows：先 CTRL_BREAK，再 terminate
                self._proc.send_signal(signal.CTRL_BREAK_EVENT)  # type: ignore[arg-type]
                time.sleep(2.0)
                if self.is_running():
                    self._proc.terminate()
            else:
                pgid = os.getpgid(self._proc.pid)  # type: ignore[arg-type]
                os.killpg(pgid, signal.SIGINT)  # 优雅中断
                t0 = time.time()
                while self.is_running() and time.time() - t0 < grace:
                    time.sleep(0.2)
                if self.is_running():
                    os.killpg(pgid, signal.SIGTERM)
                t1 = time.time()
                while self.is_running() and time.time() - t1 < 3.0:
                    time.sleep(0.2)
                if self.is_running():
                    os.killpg(pgid, signal.SIGKILL)
        except Exception:
            pass

    def unlock(self):
        # 解锁 Snakemake（幂等）
        try:
            subprocess.run(
                ["snakemake", "--unlock"],
                cwd=self.workdir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=30,
            )
        except Exception:
            pass

# -------- 原有 Worker（保留，当前未使用）--------
class Worker(QObject):
    out = pyqtSignal(str)
    done = pyqtSignal(bool)
    def __init__(self, args: list[str]):
        super().__init__(); self.args=args
    def run(self):
        env=os.environ.copy()
        if not shutil.which("conda", path=env.get("PATH","")):
            for p in [Path.home()/"miniforge3/bin", Path.home()/"mambaforge/bin", Path.home()/"miniconda3/bin"]:
                if p.exists(): env["PATH"]=str(p)+os.pathsep+env.get("PATH",""); break
        try:
            proc = subprocess.Popen(self.args, cwd=ROOT, env=env,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, bufsize=1)
            assert proc.stdout is not None
            for line in proc.stdout:
                self.out.emit(line.rstrip("\n"))
            self.done.emit(proc.wait()==0)
        except Exception as e:
            self.out.emit(f"[Worker ERROR] {e}"); self.done.emit(False)

def _hbox(*widgets):
    w=QWidget(); h=QHBoxLayout(w); h.setContentsMargins(0,0,0,0)
    for x in widgets: h.addWidget(x)
    return w

class Wizard(QWidget):
    def __init__(self):
        super().__init__(); self.setWindowTitle("Primer Designer Wizard"); self.resize(820,640)
        main=QVBoxLayout(self)
        self.stack=QStackedWidget(); main.addWidget(self.stack)
        self.stack.currentChanged.connect(self._update_default_inputs)
        self.log=TLog(); main.addWidget(self.log)
        self._build_pages()

        # 新增：运行管理器 + 信号
        self.runner = RunManager(workdir=str(ROOT))
        self.runner.line.connect(self.log.append)
        self.runner.finished.connect(self._on_run_finished)

    def _build_pages(self):
        self._page_input(); self._page_mafft(); self._page_primer3(); self._page_spec()

    def _page_input(self):
        p=SimplePage("Input & BLAST")
        
        # Batch mode selection for BLAST step
        batch_group = QGroupBox("Processing Mode")
        batch_layout = QVBoxLayout(batch_group)
        self.blast_batch_group = QButtonGroup()
        self.blast_single = QRadioButton("Single sequence")
        self.blast_multi = QRadioButton("Multiple sequences")
        self.blast_single.setChecked(True)  # Default to single
        self.blast_batch_group.addButton(self.blast_single, 0)
        self.blast_batch_group.addButton(self.blast_multi, 1)
        batch_layout.addWidget(self.blast_single)
        batch_layout.addWidget(self.blast_multi)
        p.form.addRow(batch_group)
        
        # File selection area
        self.file_selection_widget = QWidget()
        self.file_selection_layout = QVBoxLayout(self.file_selection_widget)
        
        # Single file selection
        self.single_file_widget = QWidget()
        single_layout = QFormLayout(self.single_file_widget)
        self.fa_edit = QLineEdit(); btn=QPushButton("Browse…"); btn.clicked.connect(self._choose_fa)
        single_layout.addRow("Query FASTA", _hbox(self.fa_edit,btn))
        
        # Multiple file selection
        self.multi_file_widget = QWidget()
        multi_layout = QVBoxLayout(self.multi_file_widget)
        multi_btn = QPushButton("Select Multiple FASTA Files…")
        multi_btn.clicked.connect(self._choose_multiple_fa)
        self.file_list = QListWidget()
        self.file_list.setMaximumHeight(120)
        multi_layout.addWidget(multi_btn)
        multi_layout.addWidget(QLabel("Selected files:"))
        multi_layout.addWidget(self.file_list)
        
        self.file_selection_layout.addWidget(self.single_file_widget)
        self.file_selection_layout.addWidget(self.multi_file_widget)
        self.multi_file_widget.hide()  # Start with single mode
        
        p.form.addRow("Input Files", self.file_selection_widget)
        
        # Connect batch mode changes
        self.blast_batch_group.buttonToggled.connect(self._on_blast_batch_changed)
        self.email = QLineEdit();  p.form.addRow("Email", self.email)
        self.key   = QLineEdit();  p.form.addRow("API Key", self.key)

        # BLAST
        self.task = QComboBox(); self.task.addItems(["megablast","dc-megablast","blastn"]); self.task.setCurrentText("megablast")
        self.entrez = QLineEdit()
        p.form.addRow("Task", self.task)
        p.form.addRow("Entrez query (optional)", self.entrez)

        # Homology filters
        self.min_qcov = QLineEdit("0.7"); self.min_qcov.setValidator(_float01())
        self.min_pid  = QLineEdit("0.8"); self.min_pid.setValidator(_float01())
        self.max_len  = QSpinBox(); self.max_len.setRange(50, 1_000_000); self.max_len.setValue(10_000)
        self.max_N    = QLineEdit("0.10"); self.max_N.setValidator(_float01())
        self.dedup_sp = QCheckBox(); self.dedup_sp.setChecked(True)
        self.down_w   = QCheckBox(); self.down_w.setChecked(True); self.down_w.setText("Downweight over-represented species")
        self.max_after= QSpinBox(); self.max_after.setRange(1,2000); self.max_after.setValue(60)
        p.form.addRow("Min query coverage (0-1)", self.min_qcov)
        p.form.addRow("Min identity (0-1)", self.min_pid)
        p.form.addRow("Max length (bp)", self.max_len)
        p.form.addRow("Max N fraction (0-1)", self.max_N)
        p.form.addRow("Dedup per species", self.dedup_sp)
        p.form.addRow("Downweight duplicates", self.down_w)
        p.form.addRow("Max hits after filter", self.max_after)

        # Pre-crop
        self.pre_crop = QCheckBox(); self.pre_crop.setChecked(True)
        self.pad = QSpinBox(); self.pad.setRange(0, 5000); self.pad.setValue(100)
        p.form.addRow("Pre-crop to HSP±padding", self.pre_crop)
        p.form.addRow("Padding (bp)", self.pad)

        p.next_btn.clicked.connect(self._step_blast)
        p.stop_btn.clicked.connect(self._on_stop_clicked)
        self.stack.addWidget(p)

    def _page_mafft(self):
        p=SimplePage("Conserved regions (MAFFT)")
        
        # Batch mode selection for MAFFT step
        mafft_batch_group = QGroupBox("Processing Mode")
        mafft_batch_layout = QVBoxLayout(mafft_batch_group)
        self.mafft_batch_group = QButtonGroup()
        self.mafft_single = QRadioButton("Single sequence")
        self.mafft_multi = QRadioButton("Multiple sequences")
        self.mafft_batch_group.addButton(self.mafft_single, 0)
        self.mafft_batch_group.addButton(self.mafft_multi, 1)
        mafft_batch_layout.addWidget(self.mafft_single)
        mafft_batch_layout.addWidget(self.mafft_multi)
        p.form.addRow(mafft_batch_group)
        
        # File selection area
        self.mafft_file_widget = QWidget()
        self.mafft_file_layout = QVBoxLayout(self.mafft_file_widget)
        
        # Single file selection
        self.mafft_single_widget = QWidget()
        mafft_single_layout = QFormLayout(self.mafft_single_widget)
        self.mafft_input = QLineEdit(); mafft_btn=QPushButton("Browse…"); mafft_btn.clicked.connect(self._choose_mafft_input)
        mafft_single_layout.addRow("Input file (BLAST XML)", _hbox(self.mafft_input, mafft_btn))
        
        # Multiple file selection
        self.mafft_multi_widget = QWidget()
        mafft_multi_layout = QVBoxLayout(self.mafft_multi_widget)
        mafft_multi_btn = QPushButton("Select Multiple BLAST XML Files…")
        mafft_multi_btn.clicked.connect(self._choose_multiple_mafft)
        self.mafft_file_list = QListWidget()
        self.mafft_file_list.setMaximumHeight(120)
        mafft_multi_layout.addWidget(mafft_multi_btn)
        mafft_multi_layout.addWidget(QLabel("Selected files:"))
        mafft_multi_layout.addWidget(self.mafft_file_list)
        
        self.mafft_file_layout.addWidget(self.mafft_single_widget)
        self.mafft_file_layout.addWidget(self.mafft_multi_widget)
        self.mafft_multi_widget.hide()
        
        p.form.addRow("Input Files", self.mafft_file_widget)
        
        # Connect batch mode changes
        self.mafft_batch_group.buttonToggled.connect(self._on_mafft_batch_changed)

        self.win  = QSpinBox(); self.win.setRange(12,300); self.win.setValue(20)
        self.step = QSpinBox(); self.step.setRange(1,50); self.step.setValue(4)
        self.metric = QComboBox(); self.metric.addItems(["entropy","identity","hybrid"]) ; self.metric.setCurrentText("entropy")
        self.cut   = QLineEdit("0.9"); self.cut.setValidator(_float01())
        self.colcov= QLineEdit("0.8"); self.colcov.setValidator(_float01())
        self.wincov= QLineEdit("0.8"); self.wincov.setValidator(_float01())
        # LCR
        self.lcr = QCheckBox(); self.lcr.setChecked(True)
        self.lcr_minH = QLineEdit("1.2"); self.lcr_minH.setValidator(_float_any())
        self.lcr_hpoly= QSpinBox(); self.lcr_hpoly.setRange(3,20); self.lcr_hpoly.setValue(5)
        p.form.addRow("Window (bp)", self.win)
        p.form.addRow("Step", self.step)
        p.form.addRow("Conservation metric", self.metric)
        p.form.addRow("Acceptance cutoff (0-1)", self.cut)
        p.form.addRow("Column min coverage (0-1)", self.colcov)
        p.form.addRow("Window min effective fraction (0-1)", self.wincov)
        p.form.addRow("LCR filter", self.lcr)
        p.form.addRow("LCR min entropy (bits)", self.lcr_minH)
        p.form.addRow("LCR max homopolymer (>=)", self.lcr_hpoly)
        p.next_btn.clicked.connect(self._step_mafft)
        p.stop_btn.clicked.connect(self._on_stop_clicked)
        self.stack.addWidget(p)

    def _page_primer3(self):
        p = SimplePage("Primer3")
        
        # Batch mode selection for Primer3 step
        primer3_batch_group = QGroupBox("Processing Mode")
        primer3_batch_layout = QVBoxLayout(primer3_batch_group)
        self.primer3_batch_group = QButtonGroup()
        self.primer3_single = QRadioButton("Single sequence")
        self.primer3_multi = QRadioButton("Multiple sequences")
        self.primer3_batch_group.addButton(self.primer3_single, 0)
        self.primer3_batch_group.addButton(self.primer3_multi, 1)
        primer3_batch_layout.addWidget(self.primer3_single)
        primer3_batch_layout.addWidget(self.primer3_multi)
        p.form.addRow(primer3_batch_group)
        
        # File selection area
        self.primer3_file_widget = QWidget()
        self.primer3_file_layout = QVBoxLayout(self.primer3_file_widget)
        
        # Single file selection
        self.primer3_single_widget = QWidget()
        primer3_single_layout = QFormLayout(self.primer3_single_widget)
        self.primer3_input = QLineEdit(); primer3_btn=QPushButton("Browse…"); primer3_btn.clicked.connect(self._choose_primer3_input)
        primer3_single_layout.addRow("Input file (conserved regions BED)", _hbox(self.primer3_input, primer3_btn))
        
        # Multiple file selection
        self.primer3_multi_widget = QWidget()
        primer3_multi_layout = QVBoxLayout(self.primer3_multi_widget)
        primer3_multi_btn = QPushButton("Select Multiple BED Files…")
        primer3_multi_btn.clicked.connect(self._choose_multiple_primer3)
        self.primer3_file_list = QListWidget()
        self.primer3_file_list.setMaximumHeight(120)
        primer3_multi_layout.addWidget(primer3_multi_btn)
        primer3_multi_layout.addWidget(QLabel("Selected files:"))
        primer3_multi_layout.addWidget(self.primer3_file_list)
        
        self.primer3_file_layout.addWidget(self.primer3_single_widget)
        self.primer3_file_layout.addWidget(self.primer3_multi_widget)
        self.primer3_multi_widget.hide()
        
        p.form.addRow("Input Files", self.primer3_file_widget)
        
        # Connect batch mode changes
        self.primer3_batch_group.buttonToggled.connect(self._on_primer3_batch_changed)

        # NEW: 左/右引物各自的允许区（可多段，如 100-400 800-900）
        self.left_bind  = QLineEdit("")
        self.right_bind = QLineEdit("")
        p.form.addRow("Left primer binding region(s)",  self.left_bind)
        p.form.addRow("Right primer binding region(s)", self.right_bind)

        # NEW: option to use conserved windows
        self.use_conserved = QCheckBox()
        self.use_conserved.setChecked(True)
        self.use_conserved.setText("Restrict primers to conserved windows")
        p.form.addRow("Conserved windows", self.use_conserved)

        # 基本参数
        self.size_rng = QLineEdit("90-180")
        self.num_ret = QSpinBox(); self.num_ret.setRange(1, 20); self.num_ret.setValue(5)
        self.opt_size = QSpinBox(); self.opt_size.setRange(12, 40); self.opt_size.setValue(20)
        self.min_size = QSpinBox(); self.min_size.setRange(10, 40); self.min_size.setValue(18)
        self.max_size = QSpinBox(); self.max_size.setRange(12, 80); self.max_size.setValue(27)
        self.opt_tm = QLineEdit("60.0"); self.min_tm = QLineEdit("57.0"); self.max_tm = QLineEdit("63.0")
        self.min_gc = QLineEdit("35.0"); self.max_gc = QLineEdit("65.0")
        self.gc_clamp = QSpinBox(); self.gc_clamp.setRange(0, 5); self.gc_clamp.setValue(0)
        self.max_polyx = QSpinBox(); self.max_polyx.setRange(1, 10); self.max_polyx.setValue(4)
        self.salt_m = QLineEdit("50.0"); self.salt_d = QLineEdit("1.5"); self.dntp = QLineEdit("0.6")
        self.self_any = QLineEdit("45.0"); self.self_end = QLineEdit("35.0"); self.hairpin = QLineEdit("24.0")

        p.form.addRow("Product size range", self.size_rng)
        p.form.addRow("Num return per window", self.num_ret)
        p.form.addRow("Primer size (opt/min/max)", _hbox(self.opt_size, self.min_size, self.max_size))
        p.form.addRow("Primer Tm (opt/min/max)", _hbox(self.opt_tm, self.min_tm, self.max_tm))
        p.form.addRow("Primer GC% (min/max)", _hbox(self.min_gc, self.max_gc))
        p.form.addRow("GC clamp / max poly-X", _hbox(self.gc_clamp, self.max_polyx))
        p.form.addRow("Salt monovalent / divalent / dNTP (mM)", _hbox(self.salt_m, self.salt_d, self.dntp))
        p.form.addRow("Max self-any / self-end / hairpin (Th)", _hbox(self.self_any, self.self_end, self.hairpin))

        p.next_btn.clicked.connect(self._step_primer3)
        p.stop_btn.clicked.connect(self._on_stop_clicked)
        self.stack.addWidget(p)

    def _page_spec(self):
        p=SimplePage("Specificity")
        
        # Batch mode selection for Specificity step
        spec_batch_group = QGroupBox("Processing Mode")
        spec_batch_layout = QVBoxLayout(spec_batch_group)
        self.spec_batch_group = QButtonGroup()
        self.spec_single = QRadioButton("Single sequence")
        self.spec_multi = QRadioButton("Multiple sequences")
        self.spec_batch_group.addButton(self.spec_single, 0)
        self.spec_batch_group.addButton(self.spec_multi, 1)
        spec_batch_layout.addWidget(self.spec_single)
        spec_batch_layout.addWidget(self.spec_multi)
        p.form.addRow(spec_batch_group)
        
        # File selection area
        self.spec_file_widget = QWidget()
        self.spec_file_layout = QVBoxLayout(self.spec_file_widget)
        
        # Single file selection
        self.spec_single_widget = QWidget()
        spec_single_layout = QFormLayout(self.spec_single_widget)
        self.spec_input = QLineEdit(); spec_btn=QPushButton("Browse…"); spec_btn.clicked.connect(self._choose_spec_input)
        spec_single_layout.addRow("Input file (primer design TSV)", _hbox(self.spec_input, spec_btn))
        
        # Multiple file selection
        self.spec_multi_widget = QWidget()
        spec_multi_layout = QVBoxLayout(self.spec_multi_widget)
        spec_multi_btn = QPushButton("Select Multiple TSV Files…")
        spec_multi_btn.clicked.connect(self._choose_multiple_spec)
        self.spec_file_list = QListWidget()
        self.spec_file_list.setMaximumHeight(120)
        spec_multi_layout.addWidget(spec_multi_btn)
        spec_multi_layout.addWidget(QLabel("Selected files:"))
        spec_multi_layout.addWidget(self.spec_file_list)
        
        self.spec_file_layout.addWidget(self.spec_single_widget)
        self.spec_file_layout.addWidget(self.spec_multi_widget)
        self.spec_multi_widget.hide()
        
        p.form.addRow("Input Files", self.spec_file_widget)
        
        # Connect batch mode changes
        self.spec_batch_group.buttonToggled.connect(self._on_spec_batch_changed)

        # 基本参数
        self.spec_db   = QLineEdit("nt")
        self.spec_hit  = QSpinBox(); self.spec_hit.setRange(10, 100000); self.spec_hit.setValue(1000)
        self.spec_size = QLineEdit("90-200")
        self.spec_tail = QSpinBox(); self.spec_tail.setRange(6, 20); self.spec_tail.setValue(10)
        p.form.addRow("NCBI database", self.spec_db)
        p.form.addRow("Hitlist size",  self.spec_hit)
        p.form.addRow("Amplicon size range", self.spec_size)
        p.form.addRow("3' tail (nt) for uniqueness", self.spec_tail)

        # 宿主/近缘种：Entrez 与 taxid 两种写法，合并到 entrez_query
        self.ent_in  = QLineEdit("")   # e.g. txid9606[Organism] OR txid11103[Organism]
        self.ent_ex  = QLineEdit("")   # e.g. environmental samples[All Fields]
        self.tax_in  = QLineEdit("")   # e.g. 9606,10090
        self.tax_ex  = QLineEdit("")   # e.g. 2,2157
        p.form.addRow("Entrez include (optional)", self.ent_in)
        p.form.addRow("Entrez exclude (optional)", self.ent_ex)
        p.form.addRow("TaxID include (comma sep)", self.tax_in)
        p.form.addRow("TaxID exclude (comma sep)", self.tax_ex)

        # Primer selection options
        primer_selection_group = QGroupBox("Primer Selection")
        primer_selection_layout = QVBoxLayout(primer_selection_group)
        
        self.check_all_primers = QRadioButton("Check all primers in input file")
        self.check_limited_primers = QRadioButton("Check only top N primers")
        self.check_all_primers.setChecked(True)  # Default to check all
        
        self.primer_selection_group = QButtonGroup()
        self.primer_selection_group.addButton(self.check_all_primers, 0)
        self.primer_selection_group.addButton(self.check_limited_primers, 1)
        
        primer_selection_layout.addWidget(self.check_all_primers)
        primer_selection_layout.addWidget(self.check_limited_primers)
        
        # Number input for limited mode
        self.max_primers_widget = QWidget()
        max_primers_layout = QHBoxLayout(self.max_primers_widget)
        max_primers_layout.setContentsMargins(20, 0, 0, 0)  # Indent
        max_primers_layout.addWidget(QLabel("Number of primers:"))
        self.max_primers = QSpinBox()
        self.max_primers.setRange(1, 50)
        self.max_primers.setValue(3)
        max_primers_layout.addWidget(self.max_primers)
        max_primers_layout.addStretch()
        
        primer_selection_layout.addWidget(self.max_primers_widget)
        self.max_primers_widget.setEnabled(False)  # Initially disabled
        
        # Connect signals
        self.primer_selection_group.buttonToggled.connect(self._on_primer_selection_changed)
        
        p.form.addRow(primer_selection_group)
        
        # Performance optimization options
        self.fast_mode = QCheckBox("Enable fast mode (reduced hitlist)")
        self.fast_mode.setChecked(True)  # Default to enabled for better user experience
        
        p.form.addRow("", QLabel())  # Spacer
        p.form.addRow("Performance Optimizations:", QLabel())
        p.form.addRow("Fast mode", self.fast_mode)

        p.next_btn.setText("Run Specificity & Finish")
        def _go():
            # Get batch mode and validate inputs
            batch_mode = self._get_current_batch_mode("specificity")
            cfg_update = {
                'batch_modes': self._get_comprehensive_batch_modes("specificity", batch_mode),
                'specificity': {
                    'db': self.spec_db.text().strip() or "nt",
                    'hitlist': int(self.spec_hit.value()),
                    'size_range': self.spec_size.text().strip(),
                    'min_tail': int(self.spec_tail.value()),
                    'entrez_include': (self.ent_in.text().strip() or None),
                    'entrez_exclude': (self.ent_ex.text().strip() or None),
                    'taxid_include': (self.tax_in.text().strip() or None),
                    'taxid_exclude': (self.tax_ex.text().strip() or None),
                    # Performance optimizations
                    'fast_mode': bool(self.fast_mode.isChecked()),
                    # Primer selection mode
                    'check_all_primers': bool(self.check_all_primers.isChecked()),
                    'max_primers': int(self.max_primers.value()) if self.check_limited_primers.isChecked() else None,
                }
            }
            
            if batch_mode == "single":
                # Single file mode
                input_file = self.spec_input.text().strip()
                if not self._validate_input_file(input_file, ['.tsv'], 'Specificity step'):
                    return
                if not self._validate_tsv_content(input_file):
                    return
                cfg_update['custom_primer_input'] = input_file
            else:
                # Multiple file mode
                files = [self.spec_file_list.item(i).text() for i in range(self.spec_file_list.count())]
                if not files:
                    QMessageBox.warning(self, "Missing Files", "Please select TSV files for batch processing.")
                    return
                
                # Validate all files exist and are TSV
                for file_path in files:
                    if not self._validate_input_file(file_path, ['.tsv'], 'Specificity step'):
                        return
                    if not self._validate_tsv_content(file_path):
                        return
                
                # Extract sample names and create mappings
                samples, file_mapping = self._extract_sample_names_from_files(files)
                cfg_update['custom_primer_inputs'] = file_mapping
            
            self._merge_cfg(cfg_update)
            self._run_until("specificity")
        p.next_btn.clicked.connect(_go)
        p.stop_btn.clicked.connect(self._on_stop_clicked)
        self.stack.addWidget(p)

    def _choose_fa(self):
        f,_=QFileDialog.getOpenFileName(self,"Choose FASTA",str(ROOT))
        if f: self.fa_edit.setText(f)
    
    def _choose_multiple_fa(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Choose Multiple FASTA Files", str(ROOT), "FASTA files (*.fasta *.fa *.fas)")
        if files:
            self.file_list.clear()
            for f in files:
                self.file_list.addItem(f)
    
    def _choose_multiple_mafft(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Choose Multiple BLAST XML Files", str(ROOT/"blast"), "XML files (*.xml)")
        if files:
            self.mafft_file_list.clear()
            for f in files:
                self.mafft_file_list.addItem(f)
    
    def _choose_multiple_primer3(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Choose Multiple BED Files", str(ROOT/"mafft"), "BED files (*.bed)")
        if files:
            self.primer3_file_list.clear()
            for f in files:
                self.primer3_file_list.addItem(f)
    
    def _choose_multiple_spec(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Choose Multiple TSV Files", str(ROOT/"primer"), "TSV files (*.tsv)")
        if files:
            self.spec_file_list.clear()
            for f in files:
                self.spec_file_list.addItem(f)

    def _choose_mafft_input(self):
        f,_=QFileDialog.getOpenFileName(self,"Choose BLAST XML file",str(ROOT/"blast"),"XML files (*.xml)")
        if f: self.mafft_input.setText(f)

    def _choose_primer3_input(self):
        f,_=QFileDialog.getOpenFileName(self,"Choose conserved regions BED file",str(ROOT/"mafft"),"BED files (*.bed)")
        if f: self.primer3_input.setText(f)

    def _choose_spec_input(self):
        f,_=QFileDialog.getOpenFileName(self, "Choose primer design TSV file", str(ROOT/"primer"), "TSV files (*.tsv)")
        if f: self.spec_input.setText(f)
    
    def _extract_sample_names_from_files(self, file_paths):
        """Extract sample names from file paths using filename stems"""
        samples = []
        file_mapping = {}
        
        for file_path in file_paths:
            path_obj = Path(file_path)
            sample_name = path_obj.stem
            
            # Remove common suffixes to get base sample name
            suffixes_to_remove = ['.aln', '.conserved', '.raw', '.specificity']
            for suffix in suffixes_to_remove:
                if sample_name.endswith(suffix):
                    sample_name = sample_name[:-len(suffix)]
                    break
            
            samples.append(sample_name)
            file_mapping[sample_name] = file_path
        
        return samples, file_mapping
    
    def _get_current_batch_mode(self, step):
        """Get current batch mode selection for a step"""
        if step == "blast_remote":
            return "multi" if hasattr(self, 'blast_multi') and self.blast_multi.isChecked() else "single"
        elif step == "mafft_conserved":
            return "multi" if hasattr(self, 'mafft_multi') and self.mafft_multi.isChecked() else "single"
        elif step == "primer3_design":
            return "multi" if hasattr(self, 'primer3_multi') and self.primer3_multi.isChecked() else "single"
        elif step == "specificity":
            return "multi" if hasattr(self, 'spec_multi') and self.spec_multi.isChecked() else "single"
        return "single"
    
    def _get_comprehensive_batch_modes(self, current_step, current_mode):
        """Get comprehensive batch modes, setting all subsequent steps to multi if current is multi"""
        steps_order = ["blast_remote", "mafft_conserved", "primer3_design", "specificity"]
        batch_modes = {}
        
        # Get current step index
        try:
            current_index = steps_order.index(current_step)
        except ValueError:
            current_index = 0
            
        # Set batch modes for all steps
        for i, step in enumerate(steps_order):
            if i < current_index:
                # For previous steps, get their current mode
                batch_modes[step] = self._get_current_batch_mode(step)
            elif i == current_index:
                # For current step, use the provided mode
                batch_modes[step] = current_mode
            else:
                # For subsequent steps, use multi if current step is multi, otherwise get their current mode
                if current_mode == "multi":
                    batch_modes[step] = "multi"
                else:
                    batch_modes[step] = self._get_current_batch_mode(step)
        
        return batch_modes
    
    def _on_blast_batch_changed(self, button, checked):
        """Handle batch mode changes for BLAST step"""
        if not checked:
            return
        if button == self.blast_single:
            self.multi_file_widget.hide()
            self.single_file_widget.show()
        else:
            self.single_file_widget.hide()
            self.multi_file_widget.show()
    
    def _on_mafft_batch_changed(self, button, checked):
        """Handle batch mode changes for MAFFT step"""
        if not checked:
            return
        if button == self.mafft_single:
            self.mafft_multi_widget.hide()
            self.mafft_single_widget.show()
        else:
            self.mafft_single_widget.hide()
            self.mafft_multi_widget.show()
    
    def _on_primer3_batch_changed(self, button, checked):
        """Handle batch mode changes for Primer3 step"""
        if not checked:
            return
        if button == self.primer3_single:
            self.primer3_multi_widget.hide()
            self.primer3_single_widget.show()
        else:
            self.primer3_single_widget.hide()
            self.primer3_multi_widget.show()
    
    def _on_spec_batch_changed(self, button, checked):
        """Handle batch mode changes for Specificity step"""
        if not checked:
            return
        if button == self.spec_single:
            self.spec_multi_widget.hide()
            self.spec_single_widget.show()
        else:
            self.spec_single_widget.hide()
            self.spec_multi_widget.show()
    
    def _on_primer_selection_changed(self, button, checked):
        """Handle primer selection mode changes"""
        if not checked:
            return
        if button == self.check_all_primers:
            self.max_primers_widget.setEnabled(False)
        else:
            self.max_primers_widget.setEnabled(True)

    def _update_default_inputs(self, index):
        """Update default input files and batch modes based on previous step outputs"""
        # Update batch mode defaults based on previous step
        if index == 1 and hasattr(self, 'mafft_batch_group'):  # MAFFT page
            if hasattr(self, 'blast_batch_group'):
                if self.blast_multi.isChecked():
                    self.mafft_multi.setChecked(True)
                    self._on_mafft_batch_changed(self.mafft_multi, True)
                    self._populate_mafft_multi_files()
                else:
                    self.mafft_single.setChecked(True)
                    self._on_mafft_batch_changed(self.mafft_single, True)
        
        elif index == 2 and hasattr(self, 'primer3_batch_group'):  # Primer3 page
            if hasattr(self, 'mafft_batch_group'):
                if self.mafft_multi.isChecked():
                    self.primer3_multi.setChecked(True)
                    self._on_primer3_batch_changed(self.primer3_multi, True)
                    self._populate_primer3_multi_files()
                else:
                    self.primer3_single.setChecked(True)
                    self._on_primer3_batch_changed(self.primer3_single, True)
        
        elif index == 3 and hasattr(self, 'spec_batch_group'):  # Specificity page
            if hasattr(self, 'primer3_batch_group'):
                if self.primer3_multi.isChecked():
                    self.spec_multi.setChecked(True)
                    self._on_spec_batch_changed(self.spec_multi, True)
                    self._populate_spec_multi_files()
                else:
                    self.spec_single.setChecked(True)
                    self._on_spec_batch_changed(self.spec_single, True)
        
        # Update default input files for single mode
        self._populate_single_mode_defaults(index)
    
    def _populate_single_mode_defaults(self, index):
        """Populate default input files for single mode based on previous step outputs"""
        if not hasattr(self, 'fa_edit') or not self.fa_edit.text():
            return  # No sample name available yet

        sample_name = Path(self.fa_edit.text()).stem

        # MAFFT page (index 1) - default to BLAST XML output
        if index == 1 and hasattr(self, 'mafft_input') and not self.mafft_input.text():
            if hasattr(self, 'mafft_single') and self.mafft_single.isChecked():
                blast_file = ROOT / "blast" / f"{sample_name}.xml"
                if blast_file.exists():
                    self.mafft_input.setText(str(blast_file))

        # Primer3 page (index 2) - default to conserved regions BED output
        elif index == 2 and hasattr(self, 'primer3_input') and not self.primer3_input.text():
            if hasattr(self, 'primer3_single') and self.primer3_single.isChecked():
                bed_file = ROOT / "mafft" / f"{sample_name}.conserved.bed"
                if bed_file.exists():
                    self.primer3_input.setText(str(bed_file))

        # Specificity page (index 3) - default to primer design TSV output
        elif index == 3 and hasattr(self, 'spec_input') and not self.spec_input.text():
            if hasattr(self, 'spec_single') and self.spec_single.isChecked():
                tsv_file = ROOT / "primer" / f"{sample_name}.raw.tsv"
                if tsv_file.exists():
                    self.spec_input.setText(str(tsv_file))
    
    def _get_samples_from_config(self):
        """Get samples list from config file"""
        try:
            if CONFIG_YML.exists():
                cfg = yaml.safe_load(CONFIG_YML.read_text())
                return cfg.get("samples", [])
        except Exception:
            pass
        return []
    
    def _populate_mafft_multi_files(self):
        """Populate MAFFT multi-file list with BLAST XML outputs"""
        if not hasattr(self, 'mafft_file_list'):
            return
        
        samples = self._get_samples_from_config()
        if not samples:
            return
        
        self.mafft_file_list.clear()
        for sample in samples:
            blast_file = ROOT / "blast" / f"{sample}.xml"
            if blast_file.exists():
                self.mafft_file_list.addItem(str(blast_file))
    
    def _populate_primer3_multi_files(self):
        """Populate Primer3 multi-file list with conserved BED outputs"""
        if not hasattr(self, 'primer3_file_list'):
            return
        
        samples = self._get_samples_from_config()
        if not samples:
            return
        
        self.primer3_file_list.clear()
        for sample in samples:
            bed_file = ROOT / "mafft" / f"{sample}.conserved.bed"
            if bed_file.exists():
                self.primer3_file_list.addItem(str(bed_file))
    
    def _populate_spec_multi_files(self):
        """Populate Specificity multi-file list with primer TSV outputs"""
        if not hasattr(self, 'spec_file_list'):
            return
        
        samples = self._get_samples_from_config()
        if not samples:
            return
        
        self.spec_file_list.clear()
        for sample in samples:
            tsv_file = ROOT / "primer" / f"{sample}.raw.tsv"
            if tsv_file.exists():
                self.spec_file_list.addItem(str(tsv_file))

    def _validate_input_file(self, file_path, expected_extensions, step_name):
        """Validate input file exists and has correct extension"""
        if not file_path:
            QMessageBox.warning(self, "Missing Input",
                              f"Please select an input file for {step_name}.")
            return False

        file_obj = Path(file_path)
        if not file_obj.exists():
            QMessageBox.warning(self, "File Not Found",
                              f"Input file does not exist:\n{file_path}\n\n"
                              f"Please check the path and select a valid file.")
            return False

        if file_obj.suffix.lower() not in expected_extensions:
            ext_list = ", ".join(expected_extensions)
            QMessageBox.warning(self, "Invalid File Type",
                              f"Invalid file type for {step_name}.\n\n"
                              f"Expected: {ext_list}\n"
                              f"Got: {file_obj.suffix}\n\n"
                              f"Please select a file with the correct extension.")
            return False

        return True

    def _validate_xml_content(self, file_path):
        """Validate that XML file contains BLAST results"""
        try:
            with open(file_path, 'r') as f:
                content = f.read(1000)  # Read first 1000 chars
                if 'BlastOutput' not in content and 'blast' not in content.lower():
                    QMessageBox.warning(self, "Invalid Content",
                                      f"File does not appear to be a BLAST XML file:\n{file_path}\n\n"
                                      f"Please select a valid BLAST XML output file.")
                    return False
        except Exception as e:
            QMessageBox.warning(self, "File Read Error",
                              f"Cannot read file:\n{file_path}\n\nError: {str(e)}")
            return False
        return True

    def _validate_bed_content(self, file_path):
        """Validate that BED file has correct format"""
        try:
            with open(file_path, 'r') as f:
                line = f.readline().strip()
                if line and len(line.split('\t')) < 3:
                    QMessageBox.warning(self, "Invalid Format",
                                      f"File does not appear to be a valid BED file:\n{file_path}\n\n"
                                      f"BED files should have at least 3 tab-separated columns.")
                    return False
        except Exception as e:
            QMessageBox.warning(self, "File Read Error",
                              f"Cannot read file:\n{file_path}\n\nError: {str(e)}")
            return False
        return True

    def _validate_tsv_content(self, file_path):
        """Validate that TSV file has primer data"""
        try:
            with open(file_path, 'r') as f:
                header = f.readline().strip()
                if 'primer' not in header.lower() and 'left' not in header.lower():
                    QMessageBox.warning(self, "Invalid Content",
                                      f"File does not appear to be a primer design TSV:\n{file_path}\n\n"
                                      f"Expected primer-related column headers.")
                    return False
        except Exception as e:
            QMessageBox.warning(self, "File Read Error",
                              f"Cannot read file:\n{file_path}\n\nError: {str(e)}")
            return False
        return True

    def _normalize_path_for_environment(self, path):
        """Convert paths to format compatible with current environment"""
        if not path:
            return path
        
        # Convert Windows paths to Unix-style for consistency
        path = str(path).replace('\\', '/')
        
        # Check if we're in WSL environment vs Windows environment
        import os
        import subprocess
        
        try:
            # Check if we can run WSL commands
            subprocess.run(['uname'], capture_output=True, timeout=1)
            # If we get here, we're in a Unix-like environment (WSL/Linux)
            # Keep paths as-is, they should work
            return path
        except (subprocess.TimeoutExpired, FileNotFoundError, subprocess.SubprocessError):
            # We're in Windows environment, need path conversion
            if os.name == 'nt':
                # Convert /mnt/c/ to C:/ (WSL to Windows)
                if path.startswith('/mnt/c/'):
                    win_path = path.replace('/mnt/c/', 'C:/')
                    if Path(win_path).exists():
                        return win_path
                
                # Convert /c/ to C:/ (Git Bash to Windows)
                elif path.startswith('/c/'):
                    win_path = path.replace('/c/', 'C:/')
                    if Path(win_path).exists():
                        return win_path
                
                # If path starts with /[letter]/, convert to [letter]:/
                elif len(path) > 2 and path[0] == '/' and path[2] == '/':
                    drive_letter = path[1].upper()
                    win_path = f"{drive_letter}:{path[2:]}"
                    if Path(win_path).exists():
                        return win_path
        
        return path
    
    def _normalize_paths_in_config(self, cfg):
        """Recursively normalize all paths in config"""
        if isinstance(cfg, dict):
            for key, value in cfg.items():
                if isinstance(value, dict):
                    self._normalize_paths_in_config(value)
                elif isinstance(value, str) and ('/' in value or '\\' in value):
                    # This looks like a file path, normalize it
                    cfg[key] = self._normalize_path_for_environment(value)
        return cfg
    
    def _merge_cfg(self, patch:dict):
        cfg=yaml.safe_load(CONFIG_YML.read_text()) if CONFIG_YML.exists() else {}
        def rec(a,b):
            for k,v in b.items():
                if v is None:
                    # Remove key if value is None
                    a.pop(k, None)
                elif isinstance(v,dict): 
                    a.setdefault(k,{}); rec(a[k],v)
                else: 
                    a[k]=v
        rec(cfg,patch)
        
        # Normalize all paths in the final config
        cfg = self._normalize_paths_in_config(cfg)
        
        CONFIG_YML.write_text(yaml.safe_dump(cfg,sort_keys=False))

    # ---------- 新的运行入口：可停止 ----------
    def _run_until(self, rule):
        # 先把当前页控件禁用，仅保留 Stop
        self._set_controls_enabled(False)
        self.log.append(f"\n▶ Snakemake --until {rule}\n")
        # Try different Snakemake paths for different environments
        snake_candidates = [
            str(Path(sys.executable).with_name("snakemake")),  # Same dir as Python
            str(Path(sys.executable).with_name("snakemake.exe")),  # Windows executable
            shutil.which("snakemake"),  # In PATH
            "/home/whiteasyao/conda-envs/primer_env/bin/snakemake",  # WSL conda env
            "C:/Anaconda3/envs/first/Scripts/snakemake.exe",  # Conda env on Windows
            "C:/Anaconda3/Scripts/snakemake.exe",  # Base conda on Windows
        ]
        
        snake = None
        for candidate in snake_candidates:
            if candidate and Path(candidate).exists():
                snake = candidate
                break
        
        if not snake:
            self._set_controls_enabled(True)
            QMessageBox.critical(self, "Snakemake Not Found",
                                 "Snakemake not found on PATH.\n\n"
                                 "Please install Snakemake using:\n"
                                 "  mamba install -c conda-forge -c bioconda snakemake mamba\n\n"
                                 "Or in WSL environment if needed.")
            self.log.append("[ERROR] snakemake not found on PATH"); return
        frontend = "mamba" if (Path(sys.executable).with_name("mamba").exists() or shutil.which("mamba")) else "conda"

        # Update config with custom input files
        self._update_config_with_custom_inputs(rule)

        cfg = yaml.safe_load(CONFIG_YML.read_text()) if CONFIG_YML.exists() else {}
        samples = cfg.get("samples", [])
        if not samples:
            # Try to get samples from GUI state
            if hasattr(self, 'fa_edit') and self.fa_edit.text():
                samples = [Path(self.fa_edit.text()).stem]
            elif hasattr(self, 'file_list') and self.file_list.count() > 0:
                # Extract from multi-file list
                files = [self.file_list.item(i).text() for i in range(self.file_list.count())]
                samples, _ = self._extract_sample_names_from_files(files)
        
        if not samples:
            self._set_controls_enabled(True)
            QMessageBox.warning(self, "Missing Samples",
                              "Please select input files on the first page and click Next.")
            return
        
        # Use --until without specifying concrete targets - let Snakemake resolve them
        args = [snake, "-j", str(THREADS), "--use-conda", "--conda-frontend", frontend,
                "--rerun-triggers", "params", "--until", rule]
        self.log.append("CMD: " + " "+" ".join(args))

        # 以可中断方式启动
        env=os.environ.copy()
        if not shutil.which("conda", path=env.get("PATH","")):
            for p in [Path.home()/"miniforge3/bin", Path.home()/"mambaforge/bin", Path.home()/"miniconda3/bin"]:
                if p.exists(): env["PATH"]=str(p)+os.pathsep+env.get("PATH",""); break
        self.runner.start(args, env=env)

    def _update_config_with_custom_inputs(self, rule):
        """Update config file with custom input files for each step"""
        cfg_update = {}

        # For steps that use custom inputs, update the config
        if rule == "mafft_conserved" and hasattr(self, 'mafft_input'):
            input_file = self.mafft_input.text().strip()
            if input_file:
                cfg_update['custom_blast_input'] = input_file

        elif rule == "primer3_design" and hasattr(self, 'primer3_input'):
            input_file = self.primer3_input.text().strip()
            if input_file:
                cfg_update['custom_bed_input'] = input_file

        elif rule == "specificity" and hasattr(self, 'spec_input'):
            input_file = self.spec_input.text().strip()
            if input_file:
                cfg_update['custom_primer_input'] = input_file

        if cfg_update:
            self._merge_cfg(cfg_update)

    # ---------- 运行完成回调 ----------
    def _on_run_finished(self, rc: int):
        self.log.append(f"[run] finished with code {rc}")
        self.runner.unlock()
        self._set_controls_enabled(True)
        ok = (rc == 0)
        rule = None
        # 粗略根据当前页判断 rule（用于沿用原有 after-run 逻辑的页面推进）
        idx = self.stack.currentIndex()
        rule = ["blast_remote","mafft_conserved","primer3_design","specificity"][idx] if 0 <= idx <= 3 else "unknown"
        self._after_run(ok, rule)

    # ---------- Stop 按钮 ----------
    def _on_stop_clicked(self):
        if self.runner.is_running():
            self.log.append("[run] stopping current step…")
            self.runner.stop()
            self.runner.unlock()
            self._set_controls_enabled(True)

    # ---------- 启用/禁用当前页控件（保留 Stop） ----------
    def _set_controls_enabled(self, enabled: bool):
        page = self.stack.currentWidget()
        if not isinstance(page, SimplePage):
            self.setEnabled(enabled); return
        # 禁/启 Form 里的所有输入控件
        for r in range(page.form.rowCount()):
            for role in (QFormLayout.ItemRole.LabelRole, QFormLayout.ItemRole.FieldRole):
                it = page.form.itemAt(r, role)
                if it is None: continue
                w = it.widget()
                if w is not None:
                    w.setEnabled(enabled)
        page.next_btn.setEnabled(enabled)
        page.stop_btn.setEnabled(not enabled)

    def _after_run(self, ok:bool, rule:str):
        if ok:
            # 成功则跳到下一页
            self.stack.setCurrentIndex(self.stack.currentIndex()+1); return

        # Check for specific primer3 insufficient region error
        if rule == "primer3_design" and self._check_for_region_error():
            return  # Handled by _check_for_region_error

        resp=QMessageBox.critical(self, "Step Failed",
                                  f"Rule '{rule}' failed to execute.\n\n"
                                  f"Please check the log output above for details.\n"
                                  f"Choose an action:",
                                  QMessageBox.StandardButton.Retry |
                                  QMessageBox.StandardButton.Abort |
                                  QMessageBox.StandardButton.Ignore)
        if resp==QMessageBox.StandardButton.Retry:
            self._run_until(rule)
        elif resp==QMessageBox.StandardButton.Ignore:
            pass
        else:
            QApplication.quit()

    def _check_for_region_error(self) -> bool:
        """Check if the error is due to insufficient regions and provide options."""
        log_text = self.log.toPlainText()
        if ("too short after intersection" in log_text or
            "No allowed regions after intersecting" in log_text):
            msg_box = QMessageBox(self)
            msg_box.setWindowTitle("Insufficient Primer Regions")
            msg_box.setText("The intersection of your primer binding regions with conserved windows is too short for primer design.")
            msg_box.setDetailedText(log_text)
            msg_box.setInformativeText("What would you like to do?")
            adjust_btn = msg_box.addButton("Adjust Regions", QMessageBox.ButtonRole.ActionRole)
            no_conserved_btn = msg_box.addButton("Ignore Conserved Windows", QMessageBox.ButtonRole.ActionRole)
            cancel_btn = msg_box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
            msg_box.exec()
            clicked_btn = msg_box.clickedButton()
            if clicked_btn == adjust_btn:
                return True
            elif clicked_btn == no_conserved_btn:
                self.use_conserved.setChecked(False)
                self._step_primer3()
                return True
            else:
                return True
        return False

    def _step_blast(self):
        # Check email first
        if "@" not in self.email.text():
            QMessageBox.warning(self, "Missing Email", "A valid email address is required.")
            return
        
        # Get batch mode and validate inputs
        batch_mode = self._get_current_batch_mode("blast_remote")
        cfg_update = {
            'batch_modes': self._get_comprehensive_batch_modes("blast_remote", batch_mode),
            'ncbi': {
                'email': self.email.text(),
                'api_key': self.key.text(),
                'db': 'nt',
                'hitlist': 120,
                'task': self.task.currentText(),
                'entrez_query': (self.entrez.text().strip() or None),
            },
            'homology_filter': {
                'min_qcov': float(self.min_qcov.text()),
                'min_pident': float(self.min_pid.text()),
                'max_len': int(self.max_len.value()),
                'max_N_frac': float(self.max_N.text()),
                'per_species_one': bool(self.dedup_sp.isChecked()),
                'downweight_duplicates': bool(self.down_w.isChecked()),
                'max_after_filter': int(self.max_after.value()),
                'pre_crop': bool(self.pre_crop.isChecked()),
                'pad': int(self.pad.value()),
            }
        }
        
        if batch_mode == "single":
            # Single file mode
            if not self.fa_edit.text() or not Path(self.fa_edit.text()).exists():
                QMessageBox.warning(self, "Missing File", "FASTA file not found or not selected.")
                return
            cfg_update['samples'] = [Path(self.fa_edit.text()).stem]
            cfg_update['input_fasta'] = self.fa_edit.text()
        else:
            # Multiple file mode
            files = [self.file_list.item(i).text() for i in range(self.file_list.count())]
            if not files:
                QMessageBox.warning(self, "Missing Files", "Please select FASTA files for batch processing.")
                return
            
            # Validate all files exist
            for file_path in files:
                if not Path(file_path).exists():
                    QMessageBox.warning(self, "File Not Found", f"File not found: {file_path}")
                    return
            
            # Extract sample names and create mappings
            samples, file_mapping = self._extract_sample_names_from_files(files)
            cfg_update['samples'] = samples
            cfg_update['input_fastas'] = file_mapping
            
            # Clear old conflicting entries that might exist from previous runs
            cfg_update['input_fasta'] = None  # Clear single file entry
            cfg_update['custom_blast_input'] = None
            cfg_update['custom_blast_inputs'] = None
            cfg_update['custom_bed_input'] = None 
            cfg_update['custom_bed_inputs'] = None
            cfg_update['custom_primer_input'] = None
            cfg_update['custom_primer_inputs'] = None
        
        self._merge_cfg(cfg_update)
        
        # Debug: Check final config state
        final_cfg = yaml.safe_load(CONFIG_YML.read_text()) if CONFIG_YML.exists() else {}
        self.log.append(f"[DEBUG] Final config samples: {final_cfg.get('samples', [])}")
        self.log.append(f"[DEBUG] Final config batch_modes: {final_cfg.get('batch_modes', {})}")
        self.log.append(f"[DEBUG] Final config input_fastas: {final_cfg.get('input_fastas', {})}")
        
        # Verify input files exist
        if batch_mode == "multi" and "input_fastas" in final_cfg:
            for sample, fasta_path in final_cfg["input_fastas"].items():
                exists = Path(fasta_path).exists()
                self.log.append(f"[DEBUG] Input file {sample}: {fasta_path} exists: {exists}")
        
        self._run_until("blast_remote")

    def _step_mafft(self):
        # Validate thresholds first
        try:
            cut=float(self.cut.text()); col=float(self.colcov.text()); win=float(self.wincov.text())
            if not (0<cut<=1 and 0<col<=1 and 0<win<=1): raise ValueError
        except ValueError:
            QMessageBox.warning(self, "Invalid Values",
                              "Cut/coverage thresholds must be values between 0 and 1.")
            return
        
        # Get batch mode and validate inputs
        batch_mode = self._get_current_batch_mode("mafft_conserved")
        cfg_update = {
            'batch_modes': self._get_comprehensive_batch_modes("mafft_conserved", batch_mode),
            'entropy': {
                'window': self.win.value(), 'step': self.step.value(),
                'metric': self.metric.currentText(), 'cutoff': cut,
                'col_min_coverage': col, 'win_min_cov_frac': win,
                'lcr_filter': True if self.lcr.isChecked() else False,
                'lcr_min_entropy_bits': float(self.lcr_minH.text()),
                'lcr_max_homopolymer': int(self.lcr_hpoly.value()),
            }
        }
        
        if batch_mode == "single":
            # Single file mode
            input_file = self.mafft_input.text().strip()
            if not self._validate_input_file(input_file, ['.xml'], 'MAFFT step'):
                return
            if not self._validate_xml_content(input_file):
                return
            cfg_update['custom_blast_input'] = input_file
        else:
            # Multiple file mode
            files = [self.mafft_file_list.item(i).text() for i in range(self.mafft_file_list.count())]
            if not files:
                QMessageBox.warning(self, "Missing Files", "Please select BLAST XML files for batch processing.")
                return
            
            # Validate all files exist and are XML
            for file_path in files:
                if not self._validate_input_file(file_path, ['.xml'], 'MAFFT step'):
                    return
                if not self._validate_xml_content(file_path):
                    return
            
            # Extract sample names and create mappings
            samples, file_mapping = self._extract_sample_names_from_files(files)
            cfg_update['custom_blast_inputs'] = file_mapping
        
        self._merge_cfg(cfg_update)
        self._run_until("mafft_conserved")

    def _step_primer3(self):
        # Validate format patterns first
        import re
        if not re.fullmatch(r"\d+-\d+( \d+-\d+)*", self.size_rng.text().strip()):
            QMessageBox.warning(self, "Invalid Format",
                              "Size range format should be like: 90-180 or '90-120 150-220'")
            return
        fmt = r"\d+-\d+( \d+-\d+)*"
        lb = self.left_bind.text().strip()
        rb = self.right_bind.text().strip()
        if lb and (not re.fullmatch(fmt, lb)):
            QMessageBox.warning(self, "Invalid Format",
                              "Left region format should be like: '100-400 800-900'")
            return
        if rb and (not re.fullmatch(fmt, rb)):
            QMessageBox.warning(self, "Invalid Format",
                              "Right region format should be like: '1200-1500 2000-2100'")
            return
        
        # Get batch mode and validate inputs
        batch_mode = self._get_current_batch_mode("primer3_design")
        cfg_update = {
            'batch_modes': self._get_comprehensive_batch_modes("primer3_design", batch_mode),
            'p3': {
                'left_bind': lb or None,
                'right_bind': rb or None,
                'use_conserved_windows': bool(self.use_conserved.isChecked()),
                'size_range': self.size_rng.text().strip(),
                'num_return': self.num_ret.value(),
                'opt_size': self.opt_size.value(),
                'min_size': self.min_size.value(),
                'max_size': self.max_size.value(),
                'opt_tm': float(self.opt_tm.text()),
                'min_tm': float(self.min_tm.text()),
                'max_tm': float(self.max_tm.text()),
                'min_gc': float(self.min_gc.text()),
                'max_gc': float(self.max_gc.text()),
                'gc_clamp': self.gc_clamp.value(),
                'max_polyx': self.max_polyx.value(),
                'salt_monovalent': float(self.salt_m.text()),
                'salt_divalent': float(self.salt_d.text()),
                'dntp_conc': float(self.dntp.text()),
                'max_self_any_th': float(self.self_any.text()),
                'max_self_end_th': float(self.self_end.text()),
                'max_hairpin_th': float(self.hairpin.text()),
            }
        }
        
        if batch_mode == "single":
            # Single file mode
            input_file = self.primer3_input.text().strip()
            if not self._validate_input_file(input_file, ['.bed'], 'Primer3 step'):
                return
            if not self._validate_bed_content(input_file):
                return
            cfg_update['custom_bed_input'] = input_file
        else:
            # Multiple file mode
            files = [self.primer3_file_list.item(i).text() for i in range(self.primer3_file_list.count())]
            if not files:
                QMessageBox.warning(self, "Missing Files", "Please select BED files for batch processing.")
                return
            
            # Validate all files exist and are BED
            for file_path in files:
                if not self._validate_input_file(file_path, ['.bed'], 'Primer3 step'):
                    return
                if not self._validate_bed_content(file_path):
                    return
            
            # Extract sample names and create mappings
            samples, file_mapping = self._extract_sample_names_from_files(files)
            cfg_update['custom_bed_inputs'] = file_mapping
        
        self._merge_cfg(cfg_update)
        self._run_until("primer3_design")

class SimplePage(QWidget):
    def __init__(self,title:str):
        super().__init__(); v=QVBoxLayout(self)
        lab=QLabel(f"<b>{title}</b>"); lab.setAlignment(Qt.AlignmentFlag.AlignHCenter); v.addWidget(lab)
        self.form=QFormLayout(); v.addLayout(self.form)
        # 按钮区：Next + Stop
        btn_bar = QHBoxLayout()
        self.next_btn=QPushButton("Next")
        self.stop_btn=QPushButton("Stop current step")
        self.stop_btn.setEnabled(False)
        btn_bar.addWidget(self.next_btn)
        btn_bar.addWidget(self.stop_btn)
        w=QWidget(); w.setLayout(btn_bar); v.addWidget(w)

class TLog(QTextEdit):
    def __init__(self): super().__init__(); self.setReadOnly(True); self.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
    def append(self, text:str): super().append(text); self.verticalScrollBar().setValue(self.verticalScrollBar().maximum())

def _float01():
    from PyQt6.QtGui import QDoubleValidator
    v=QDoubleValidator(0.0,1.0,3); v.setNotation(QDoubleValidator.Notation.StandardNotation)
    return v

def _float_any():
    from PyQt6.QtGui import QDoubleValidator
    v=QDoubleValidator(-1e9,1e9,3); v.setNotation(QDoubleValidator.Notation.StandardNotation)
    return v

if __name__ == "__main__":
    app=QApplication(sys.argv)
    w=Wizard(); w.show(); sys.exit(app.exec())