#!/usr/bin/env python3
# scripts/mafft_pick_conserved.py
#!/usr/bin/env python3
# backend/tasks/mafft_pick_conserved.py
from __future__ import annotations
from pathlib import Path
from typing import List, Tuple, Iterable, Dict
import io, re, subprocess, tempfile, sys, math
from collections import Counter, defaultdict
from Bio import SeqIO, Entrez
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Blast import NCBIXML
from tenacity import retry, wait_exponential, stop_after_attempt, retry_if_exception_type
from http.client import IncompleteRead
import urllib.error

ACC_RE = re.compile(r"[A-Z]{1,4}_?\d{3,}(?:\.\d+)?")
ORG_BRACKET = re.compile(r"\[(.+?)]\s*$")  # trailing [Organism]

# ──────────── utils ────────────

def _eprint(*a, **k):
    print(*a, file=sys.stderr, **k)

def load_query(fa: Path) -> SeqRecord:
    recs = list(SeqIO.parse(str(fa), "fasta"))
    if len(recs) != 1:
        raise ValueError("FASTA must contain exactly one record")
    return recs[0]

def _union_length(ranges: Iterable[tuple[int,int]])->int:
    xs = sorted(ranges)
    if not xs: return 0
    total = 0
    cs, ce = xs[0]
    for s,e in xs[1:]:
        if s>ce:
            total += (ce-cs); cs,ce = s,e
        else:
            ce = max(ce,e)
    total += (ce-cs)
    return total

def _union_span(ranges: Iterable[tuple[int,int]])->tuple[int,int]:
    xs = sorted(ranges)
    if not xs: return (0,0)
    return (xs[0][0], max(e for _,e in xs))

# ──────────── BLAST parsing (filters + subject spans) ────────────

def parse_hits_with_filters(xml: Path, *,
                            min_qcov: float = 0.7,
                            min_pident: float = 0.8,
                            max_candidates: int = 2000) -> List[dict]:
    """
    Return list of dicts for hits passing thresholds, ordered by (qcov, pident):
      { 'acc': str, 'qcov': float, 'pident': float,
        's_start': int, 's_end': int, 'strand': '+'|'-' }
    Coordinates are 1-based inclusive on subject.
    """
    rec = NCBIXML.read(xml.open())
    qlen = getattr(rec, 'query_letters', None) or 0
    out: list[dict] = []
    for aln in rec.alignments[:max_candidates]:
        if not getattr(aln, 'hsps', None):
            continue
        q_ranges = []
        s_ranges = []
        minus_len = 0
        plus_len  = 0
        id_sum = 0
        al_sum = 0
        for h in aln.hsps:
            q_start = int(getattr(h, 'query_start', h.query_start)) - 1
            q_end   = int(getattr(h, 'query_end',   h.query_end))
            if q_end < q_start: q_start, q_end = q_end, q_start
            q_ranges.append((q_start, q_end))
            s1 = int(getattr(h, 'sbjct_start', h.sbjct_start))
            s2 = int(getattr(h, 'sbjct_end',   h.sbjct_end))
            s_start, s_end = (s1, s2) if s1 <= s2 else (s2, s1)
            s_ranges.append((s_start, s_end))
            al = int(getattr(h,'align_length', h.align_length))
            id_sum += int(getattr(h,'identities', h.identities))
            al_sum += al
            if s2 < s1:
                minus_len += al
            else:
                plus_len  += al
        if qlen <= 0 or al_sum == 0:
            continue
        qcov = _union_length(q_ranges) / float(qlen)
        pident = id_sum / float(al_sum)
        if qcov < min_qcov or pident < min_pident:
            continue
        acc = getattr(aln, 'accession', None)
        if not acc:
            for src in (getattr(aln,'hit_id',None), getattr(aln,'title',None)):
                if src:
                    m = ACC_RE.search(src)
                    if m: acc = m.group(0); break
        if not acc:
            continue
        s_start, s_end = _union_span(s_ranges)
        strand = '-' if minus_len > plus_len else '+'
        out.append({'acc':acc, 'qcov':qcov, 'pident':pident,
                    's_start':s_start, 's_end':s_end, 'strand':strand})
    out.sort(key=lambda d:(d['qcov'], d['pident']), reverse=True)
    return out

# ──────────── Entrez fetch & pre-crop ────────────

def _efetch_text(ids: list[str], *, email: str, api_key: str) -> str:
    """Grab FASTA text for a batch of IDs with retry."""
    Entrez.email = email
    Entrez.api_key = api_key

    @retry(
        reraise=True,
        wait=wait_exponential(multiplier=2, max=60),
        stop=stop_after_attempt(5),
        retry=retry_if_exception_type((IncompleteRead, urllib.error.HTTPError, urllib.error.URLError, OSError))
    )
    def _once() -> str:
        with Entrez.efetch(db="nucleotide", id=",".join(ids), rettype="fasta", retmode="text") as h:
            # 直接读文本，由上面的重试兜底
            return h.read()

    return _once()

def _efetch_batch(ids: list[str], *, email: str, api_key: str):
    """Fetch one batch; if失败则二分回退抓两次，避免某个大批次总是掉线。"""
    try:
        txt = _efetch_text(ids, email=email, api_key=api_key)
        return list(SeqIO.parse(io.StringIO(txt), "fasta"))
    except (IncompleteRead, urllib.error.HTTPError, urllib.error.URLError, OSError):
        if len(ids) == 1:
            # 单个都失败，继续抛出交给上层
            raise
        mid = len(ids) // 2
        left  = _efetch_batch(ids[:mid], email=email, api_key=api_key)
        right = _efetch_batch(ids[mid:],  email=email, api_key=api_key)
        return left + right

def efetch_fasta(accs: List[str], *, email: str, api_key: str | None):
    """Public API：分批抓取 + 回退。"""
    out: list = []
    BATCH = 80   # 原来是 200，缩小避免大响应截断
    for i in range(0, len(accs), BATCH):
        ids = accs[i:i+BATCH]
        out.extend(_efetch_batch(ids, email=email, api_key=api_key))
    return out

def _seq_quality_ok(r: SeqRecord, *, min_len:int, max_len:int, max_N_frac:float)->bool:
    s = str(r.seq).upper()
    if not (min_len <= len(s) <= max_len):
        return False
    if len(s)==0:
        return False
    nfrac = s.count('N')/len(s)
    return nfrac <= max_N_frac

def _species_key(desc:str)->str:
    m = ORG_BRACKET.search(desc)
    if m:
        return m.group(1).strip()
    toks = desc.split()
    return " ".join(toks[:2]) if toks else desc

def _crop_record(r: SeqRecord, s_start:int, s_end:int, strand:str, pad:int)->SeqRecord:
    if s_start<=0 and s_end<=0:
        return r
    L = len(r)
    a = max(1, s_start - pad)
    b = min(L, s_end   + pad)
    seq = r.seq[a-1:b]
    if strand == '-':
        seq = seq.reverse_complement()
    new = SeqRecord(Seq(str(seq).upper()), id=r.id, description=r.description)
    return new

# ──────────── MAFFT ────────────

def run_mafft(records: List[SeqRecord], threads: int = 4):
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "in.fa"
        SeqIO.write(records, fa.open("w"), "fasta")
        cmd = ["mafft", "--thread", str(threads), "--adjustdirectionaccurately", "--auto", str(fa)]
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        except FileNotFoundError:
            raise RuntimeError("MAFFT not found in current environment. Install 'mafft' (bioconda).")
        except subprocess.CalledProcessError as e:
            raise RuntimeError(f"MAFFT failed: {e.stderr.strip() or e.stdout.strip()}")
        return list(SeqIO.parse(io.StringIO(res.stdout), "fasta"))



# ──────────── Scoring: identity, entropy (weighted), coverage ────────────

def _shannon_conservation(counts: Dict[str,float]) -> float:
    # counts are weights for A/C/G/T only
    total = sum(counts.values())
    if total <= 0:
        return 0.0
    H = 0.0
    for w in counts.values():
        p = w/total
        if p>0:
            H -= p*math.log(p)  # nats
    Hnorm = H / math.log(4.0)
    return 1.0 - Hnorm  # 0..1

def _homopolymer_len(s: str) -> int:
    m = 0; cur = 0; prev = None
    for ch in s:
        if ch == prev:
            cur += 1
        else:
            prev = ch; cur = 1
        if cur > m: m = cur
    return m

def map_query_columns(aln: List[SeqRecord], qid: str, *, weights: Dict[str,float]):
    # Find query index
    qi = next((i for i, r in enumerate(aln) if r.id.split()[0] == qid), 0)
    rows = [str(r.seq) for r in aln]
    ids  = [r.id.split()[0] for r in aln]
    cols = list(zip(*rows))

    # Precompute non-query total weight
    tot_w = sum(weights.get(i,1.0) for i in ids if i != qid)
    if tot_w <= 0: tot_w = 1.0

    ident_scores: List[float] = []
    cons_scores:  List[float] = []
    coverages:    List[float] = []
    qpos:         List[int]   = []
    q_abs = 0

    for col in cols:
        if col[qi] == "-":
            # gap in query: skip mapping; still advances alignment but not query coord
            continue
        # weighted counts across non-query sequences
        cnt: Dict[str,float] = defaultdict(float)
        cov_w = 0.0
        for ch, rid in zip(col, ids):
            if rid == qid:  # exclude query from conservation calc
                continue
            b = ch.upper()
            if b in "ACGT":
                w = weights.get(rid, 1.0)
                cnt[ch] += w
                cov_w   += w
        coverage = cov_w / tot_w if tot_w>0 else 0.0
        coverages.append(coverage)

        if cov_w <= 0:
            ident_scores.append(0.0)
            cons_scores.append(0.0)
        else:
            # identity (weighted majority / covered)
            ident = (max(cnt.values()) / cov_w) if cnt else 0.0
            ident_scores.append(ident)
            # conservation via Shannon
            cons  = _shannon_conservation(cnt)
            cons_scores.append(cons)

        qpos.append(q_abs)
        q_abs += 1

    return ident_scores, cons_scores, coverages, qpos

# ──────────── Window picking with coverage & LCR ────────────

def _entropy_bits(s: str) -> float:
    if not s:
        return 0.0
    cnt = Counter(ch for ch in s if ch in 'ACGT')
    n = sum(cnt.values())
    if n == 0:
        return 0.0
    H = 0.0
    for c in cnt.values():
        p = c/n
        if p>0:
            H -= p*math.log2(p)
    return H  # bits

def is_low_complexity_query_window(qseq: str, s: int, e: int, *, min_entropy_bits: float, max_homopolymer: int) -> bool:
    sub = str(qseq[s:e]).upper()
    if _homopolymer_len(sub) >= max_homopolymer:
        return True
    if _entropy_bits(sub) < min_entropy_bits:
        return True
    return False

def pick_windows(ident: List[float], cons: List[float], cov: List[float], qpos: List[int], *,
                 window:int, step:int,
                 metric:str,
                 col_min_coverage: float,
                 win_min_cov_frac: float,
                 qseq: str,
                 lcr_filter: bool,
                 lcr_min_entropy_bits: float,
                 lcr_max_homopolymer: int) -> List[Tuple[int,int,float]]:
    out: List[Tuple[int,int,float]] = []
    L = len(cons)
    for i in range(0, L - window + 1, step):
        j = i + window
        cols = [k for k in range(i,j) if cov[k] >= col_min_coverage]
        eff_frac = len(cols) / window
        if eff_frac < win_min_cov_frac:
            continue
        if metric == 'identity':
            vals = [ident[k] for k in cols]
        elif metric == 'hybrid':
            vals = [(ident[k] + cons[k]) * 0.5 for k in cols]
        else:  # 'entropy' → conservation
            vals = [cons[k] for k in cols]
        if not vals:
            continue
        avg = sum(vals)/len(vals)
        qs = qpos[i]; qe = qpos[j-1] + 1  # [start,end)
        if lcr_filter and is_low_complexity_query_window(qseq, qs, qe,
                                                         min_entropy_bits=lcr_min_entropy_bits,
                                                         max_homopolymer=lcr_max_homopolymer):
            continue
        out.append((qs, qe, avg))
    return out

# ──────────── main API ────────────

def run_mafft_pick(query_fa: Path,
                   blast_xml: Path,
                   aln_out: Path,
                   bed_out: Path,
                   *,
                   email: str,
                   api_key: str | None,
                   max_hits: int = 100,
                   threads: int = 4,
                   window: int = 20,
                   step: int = 1,
                   # window acceptance thresholds (for scoring metric)
                   identity: float = 0.9,
                   coverage: float = 0.8,  # kept for backward compat; not used directly now
                   # homology filters
                   min_qcov: float = 0.7,
                   min_pident: float = 0.8,
                   min_len: int = 20,
                   max_len: int = 10_000,
                   max_N_frac: float = 0.10,
                   per_species_one: bool = True,
                   downweight_duplicates: bool = True,
                   max_after_filter: int = 200,
                   # pre-crop
                   pre_crop: bool = True,
                   pad: int = 100,
                   # coverage & metric
                   col_min_coverage: float = 0.8,
                   win_min_cov_frac: float = 0.8,
                   metric: str = 'entropy',  # 'entropy' | 'identity' | 'hybrid'
                   # low-complexity
                   lcr_filter: bool = True,
                   lcr_min_entropy_bits: float = 1.2,
                   lcr_max_homopolymer: int = 5,
                   # NEW: merge adjacent windows before BED output
                   merge: bool = True,
                   merge_gap: int = 0,
                   merge_score: str = "mean"  # mean|max|min (length-weighted mean)
                   ) -> bool:
    """
    Fetch homologs → (optional pre-crop) → MSA → score columns (weighted) → pick windows.
    Writes MSA FASTA + BED.
    """
    qrec = load_query(query_fa)
    qid  = qrec.id.split()[0]

    # 1) Filter BLAST hits by query‑coverage & identity and collect subject spans/strand
    hits = parse_hits_with_filters(blast_xml, min_qcov=min_qcov, min_pident=min_pident,
                                   max_candidates=max_hits*4)
    if not hits:
        _eprint("[mafft_pick] no BLAST hits passed thresholds; aborting")
        return False
    accs = [h['acc'] for h in hits][:max_hits]
    _eprint(f"[mafft_pick] hits_after_filter={len(accs)}")

    # 2) Fetch sequences
    fetched = efetch_fasta(accs, email=email, api_key=api_key)
    _eprint(f"[mafft_pick] fetched={len(fetched)} sequences from NCBI")
    # 允许多种头格式，建立"多键"索引：id、描述里提取到的 accession、去掉版本号的变体
    def _id_keys(r):
        keys = {r.id.split()[0]}
        for src in (r.description, getattr(r,'name',''), getattr(r,'id','')):
            for m in ACC_RE.findall(src):
                keys.add(m)
        # 再加不带版本号的变体
        more = {k.split('.')[0] for k in list(keys) if '.' in k}
        return keys | more
    rec_by_acc = {}
    for r in fetched:
        for k in _id_keys(r):
            rec_by_acc[k] = r
    _eprint(f"[mafft_pick] built index with {len(rec_by_acc)} keys")

    # 3) QA filter + optional pre-crop
    seqs: List[SeqRecord] = []
    for h in hits:
        if h['acc'] not in rec_by_acc: continue
        r = rec_by_acc[h['acc']]
        if pre_crop:
            r = _crop_record(r, h['s_start'], h['s_end'], h['strand'], pad)
        if _seq_quality_ok(r, min_len=min_len, max_len=max_len, max_N_frac=max_N_frac):
            seqs.append(r)
    if not seqs:
        _eprint(f"[mafft_pick] fetched={len(fetched)} matched={sum(1 for h in hits if h['acc'] in rec_by_acc)} "
                f"after_QA_pre-crop=0; try --no-pre-crop or relax --max-N-frac/--min-len")
        return False

    # 4) Dedup per species OR downweight duplicates
    if per_species_one:
        seen=set(); kept=[]
        for r in seqs:
            sp = _species_key(getattr(r, 'description', r.id))
            if sp in seen: continue
            seen.add(sp); kept.append(r)
        seqs = kept

    # compute weights for downweighting
    weights: Dict[str,float] = {}
    if downweight_duplicates:
        # weight each species to sum to ~1 across its members
        cnt = Counter(_species_key(getattr(r,'description', r.id)) for r in seqs)
        for r in seqs:
            sp = _species_key(getattr(r,'description', r.id))
            w = 1.0/max(cnt[sp], 1)
            weights[r.id.split()[0]] = w
    else:
        for r in seqs:
            weights[r.id.split()[0]] = 1.0
    # query excluded in counting, but define weight anyway
    weights[qid] = 0.0

    # 5) Cap
    seqs = seqs[:max_after_filter]
    _eprint(f"[mafft_pick] final_sequences_for_alignment={len(seqs)+1}")  # +1 for query

    # 6) Align (query first)
    aln = run_mafft([qrec] + seqs, threads=threads)
    _eprint(f"[mafft_pick] alignment_complete, total_sequences={len(aln)}")

    # 7) Write alignment FASTA
    aln_out.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(aln, aln_out.open('w'), 'fasta')

    # 8) Per‑column scoring (identity + entropy) on query positions → sliding window
    ident_scores, cons_scores, coverages, qpos = map_query_columns(aln, qid, weights=weights)

    # Choose acceptance threshold mapping for backward compat: if metric is identity, use `identity` arg as cutoff; else use same arg as cutoff too.
    metric_cut = identity

    wins = pick_windows(ident_scores, cons_scores, coverages, qpos,
                        window=window, step=step,
                        metric=metric,
                        col_min_coverage=col_min_coverage,
                        win_min_cov_frac=win_min_cov_frac,
                        qseq=str(qrec.seq),
                        lcr_filter=lcr_filter,
                        lcr_min_entropy_bits=lcr_min_entropy_bits,
                        lcr_max_homopolymer=lcr_max_homopolymer)

    # 9) Apply metric cutoff
    _eprint(f"[mafft_pick] windows_before_cutoff={len(wins)}, cutoff_threshold={metric_cut}")
    wins = [(s,e,avg) for (s,e,avg) in wins if avg >= metric_cut]
    _eprint(f"[mafft_pick] windows_after_cutoff={len(wins)}")

    # 10) (NEW) optionally merge adjacent/overlapping windows, then BED output
    if merge and wins:
        wins = merge_windows(wins, gap=merge_gap, score_mode=merge_score)
        _eprint(f"[mafft_pick] windows_after_merge={len(wins)} (gap={merge_gap}, score={merge_score})")

    # 11) BED output
    bed_out.parent.mkdir(parents=True, exist_ok=True)
    with bed_out.open('w') as f:
        for i,(s,e,avg) in enumerate(wins, 1):
            score = int(round(avg*1000))
            name  = f"conswin_{i}"
            f.write(f"{qid}\t{s}\t{e}\t{name}\t{score}\n")

    _eprint(f"[mafft_pick] wrote {len(wins)} conserved windows to BED file")
    return True

# ──────────── NEW: merge helper ────────────
def merge_windows(wins: List[Tuple[int,int,float]], *, gap:int=0, score_mode:str="mean") -> List[Tuple[int,int,float]]:
    """
    Merge windows that overlap or are within <= gap bp.
    Score of merged interval:
      - 'mean': length-weighted average of subwindow scores (default)
      - 'max' : max(subwindow_score)
      - 'min' : min(subwindow_score)
    """
    if not wins: return []
    wins = sorted(wins, key=lambda x: (x[0], x[1]))
    out: List[Tuple[int,int,float]] = []
    ms, me = wins[0][0], wins[0][1]
    # for mean we accumulate length-weighted sum
    acc_len = max(1, me - ms)
    acc_sum = wins[0][2] * acc_len
    acc_max = wins[0][2]
    acc_min = wins[0][2]
    for s,e,sc in wins[1:]:
        if s <= me + gap:  # overlap or within allowed gap → merge
            # extend boundary
            old_me = me
            me = max(me, e)
            # update stats
            seg_len = max(1, min(e, me) - max(s, ms)) if e>old_me else max(1, e - s)
            acc_len += max(1, e - s)
            acc_sum += sc * max(1, e - s)
            if sc > acc_max: acc_max = sc
            if sc < acc_min: acc_min = sc
        else:
            # flush previous
            if score_mode == "max": msc = acc_max
            elif score_mode == "min": msc = acc_min
            else: msc = acc_sum / float(acc_len)
            out.append((ms, me, msc))
            # start new
            ms, me = s, e
            acc_len = max(1, e - s)
            acc_sum = sc * acc_len
            acc_max = sc
            acc_min = sc
    # flush tail
    if score_mode == "max": msc = acc_max
    elif score_mode == "min": msc = acc_min
    else: msc = acc_sum / float(acc_len)
    out.append((ms, me, msc))
    return out