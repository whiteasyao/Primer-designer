#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Read DNA sequences from a Word file (.docx or .doc) and write each sequence
to its own FASTA file.

Usage:
  python doc_fasta_export.py /path/to/wordfile.docx -o ./out_dir -w 60
"""

import argparse
import os
import re
import sys
import tempfile
import subprocess
from pathlib import Path
from typing import List, Tuple
import tkinter as tk
from tkinter import filedialog, messagebox

IUPAC = "ACGTRYKMSWBDHVNacgtrykmswbdhvn"

def read_word_text(word_path: Path) -> str:
    """Return plain text from a .docx or .doc file."""
    suffix = word_path.suffix.lower()
    if suffix == ".docx":
        try:
            from docx import Document
        except ImportError:
            sys.exit("缺少依赖：python-docx。请先安装：pip install python-docx")
        doc = Document(str(word_path))
        # 以段落为单位合并为文本
        return "\n".join(p.text for p in doc.paragraphs)

    if suffix == ".doc":
        # 方案1：textract 直接提取
        try:
            import textract  # type: ignore
            text = textract.process(str(word_path)).decode("utf-8", errors="ignore")
            if text.strip():
                return text
        except Exception:
            # 忽略，改走方案2
            pass

        # 方案2：用 LibreOffice 转为 docx 再读
        try:
            with tempfile.TemporaryDirectory() as tmpd:
                cmd = [
                    "soffice", "--headless", "--convert-to", "docx",
                    "--outdir", tmpd, str(word_path)
                ]
                subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                converted = Path(tmpd) / (word_path.stem + ".docx")
                if not converted.exists():
                    raise RuntimeError("LibreOffice 转换失败：未生成 docx")
                return read_word_text(converted)
        except Exception as e:
            sys.exit(
                "无法读取 .doc 文件。\n"
                "请安装任一方案：\n"
                "  1) pip install textract，并在系统中安装 antiword/catdoc；或\n"
                "  2) 安装 LibreOffice 并确保 `soffice` 命令可用。\n"
                f"错误详情：{e}"
            )

    sys.exit("仅支持 .docx 或 .doc 文件。")

def is_sequence_line(line: str) -> bool:
    """
    判断该行是否主要为 DNA 序列（IUPAC 碱基）。
    规则：去除非字母后，若 IUPAC 字母占比 >= 0.9 且 IUPAC 字母数 >= 20，则认为是序列行。
    """
    letters = re.sub(r"[^A-Za-z]", "", line)
    if not letters:
        return False
    seq_letters = re.sub(f"[^{IUPAC}]", "", letters)
    return (len(seq_letters) >= 20) and (len(seq_letters) / len(letters) >= 0.9)

def clean_seq(s: str) -> str:
    """保留 IUPAC 碱基并转大写。"""
    return re.sub(f"[^{IUPAC}]", "", s).upper()

def sanitize_name(name: str) -> str:
    """清洗为安全文件名/FASTA 名称。"""
    # 去掉中文冒号/英文冒号后的描述（如“：600bp”）
    if "：" in name:
        name = name.split("：", 1)[0]
    if ":" in name:
        name = name.split(":", 1)[0]
    # 去掉 '123bp' 等长度说明
    name = re.sub(r"\s*\(?\d+\s*bp\)?", "", name, flags=re.IGNORECASE)
    name = name.strip()
    # 文件名安全化
    safe = re.sub(r"\s+", "_", name)
    safe = re.sub(r"[^0-9A-Za-z_.-]+", "_", safe)
    return (safe or "seq")[:100]

def parse_sequences(text: str) -> List[Tuple[str, str]]:
    """
    从文本中解析多条序列。
    策略：
      - 非序列行视为标题/名称行，遇到序列行开始累计；
      - 连续的序列行合并为一条记录；遇到下一个非序列行时收尾。
    """
    lines = [l.strip() for l in text.splitlines()]
    results: List[Tuple[str, str]] = []
    cur_name = None
    cur_seq_parts: List[str] = []

    def flush():
        nonlocal cur_name, cur_seq_parts
        if cur_seq_parts:
            name = sanitize_name(cur_name or f"seq_{len(results)+1}")
            seq = "".join(cur_seq_parts)
            if seq:
                results.append((name, seq))
        cur_name = None
        cur_seq_parts = []

    for line in lines:
        if not line:
            # 空行不强制 flush，以便允许序列中存在空行
            continue
        if is_sequence_line(line):
            if cur_name is None:
                cur_name = f"seq_{len(results)+1}"
            cur_seq_parts.append(clean_seq(line))
        else:
            # 新的标题/名称行
            if cur_seq_parts:
                flush()
            cur_name = line

    # 文件末尾收尾
    if cur_seq_parts:
        flush()

    # 处理重名：追加 _1, _2 ...
    seen = {}
    uniq = []
    for name, seq in results:
        if name in seen:
            seen[name] += 1
            uname = f"{name}_{seen[name]}"
        else:
            seen[name] = 1
            uname = name
        uniq.append((uname, seq))
    return uniq

def write_fasta(name: str, seq: str, outdir: Path, width: int = 60) -> Path:
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / f"{name}.fasta"
    with open(path, "w", encoding="utf-8") as f:
        f.write(f">{name}\n")
        for i in range(0, len(seq), width):
            f.write(seq[i:i+width] + "\n")
    return path

def process_file(word_path: Path, outdir: str = "fastas", width: int = 60) -> None:
    """Process a Word file and export sequences to FASTA files."""
    if not word_path.exists():
        raise FileNotFoundError(f"找不到文件：{word_path}")

    text = read_word_text(word_path)
    pairs = parse_sequences(text)
    if not pairs:
        raise ValueError("未在文档中检测到 DNA 序列。请检查文档格式或内容。")

    outdir_path = Path(outdir).expanduser().resolve()
    for name, seq in pairs:
        write_fasta(name, seq, outdir_path, width)

    return len(pairs), outdir_path

def gui_mode():
    """Run the program in GUI mode."""
    root = tk.Tk()
    root.withdraw()
    
    file_path = filedialog.askopenfilename(
        title="选择 Word 文件",
        filetypes=[("Word 文件", "*.docx *.doc"), ("所有文件", "*.*")]
    )
    
    if not file_path:
        messagebox.showinfo("取消", "操作已取消")
        return
    
    try:
        count, outdir = process_file(Path(file_path))
        messagebox.showinfo("成功", f"已导出 {count} 条序列到：{outdir}")
    except Exception as e:
        messagebox.showerror("错误", str(e))
    finally:
        root.destroy()

def main():
    if len(sys.argv) == 1:
        gui_mode()
        return
        
    ap = argparse.ArgumentParser(description="Export DNA sequences from a Word file to individual FASTA files.")
    ap.add_argument("word_file", type=str, help="Word 文件路径（.docx 或 .doc）")
    ap.add_argument("-o", "--outdir", type=str, default="fastas", help="输出目录（默认：fastas）")
    ap.add_argument("-w", "--width", type=int, default=60, help="FASTA 换行宽度（默认：60）")
    args = ap.parse_args()

    try:
        word_path = Path(args.word_file).expanduser().resolve()
        count, outdir = process_file(word_path, args.outdir, args.width)
        print(f"已导出 {count} 条序列到：{outdir}")
    except Exception as e:
        sys.exit(str(e))

if __name__ == "__main__":
    main()
