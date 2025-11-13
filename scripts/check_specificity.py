#!/usr/bin/env python3
# scripts/check_specificity.py
"""
Specificity checker for qPCR primers (post-Primer3).

- Single-primer 3' end uniqueness (contiguous tail matches ≥ min_tail)
- Pairwise uniqueness (in-silico PCR):
    same subject, facing inward, product size within range, and both 3' ends OK
- Support "exclusion/inspection library" via NCBI qBLAST Entrez query:
    --entrez-include / --entrez-exclude (free-form) and/or taxids
"""

from __future__ import annotations
from pathlib import Path
import sys, io, re, argparse
import pandas as pd
from Bio.Seq import Seq
from Bio.Blast import NCBIWWW, NCBIXML

# ────────── BLAST helpers ──────────
def _save_results_with_excel(df: pd.DataFrame, tsv_out: Path) -> None:
    """Save results to both TSV and Excel formats."""
    # Save TSV
    df.to_csv(tsv_out, sep="\t", index=False)
    
    # Save Excel
    excel_path = tsv_out.with_suffix('.xlsx')
    try:
        with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
            df.to_excel(writer, sheet_name='Specificity_Results', index=False)
        print(f"[specificity] Excel output saved to: {excel_path}", file=sys.stderr)
    except Exception as e:
        print(f"[specificity] Warning: Failed to save Excel file: {e}", file=sys.stderr)
        print("[specificity] TSV file saved successfully, continuing...", file=sys.stderr)

def _entrez_query(include: str|None, exclude: str|None,
                  taxid_in: str|None, taxid_ex: str|None) -> str|None:
    parts = []
    if include:
        parts.append(f"({include})")
    if taxid_in:
        toks = [f"txid{t.strip()}[Organism]" for t in taxid_in.split(",") if t.strip()]
        if toks: parts.append("(" + " OR ".join(toks) + ")")
    q = " AND ".join(parts) if parts else None
    ex_parts = []
    if exclude:
        ex_parts.append(f"({exclude})")
    if taxid_ex:
        toks = [f"txid{t.strip()}[Organism]" for t in taxid_ex.split(",") if t.strip()]
        if toks: ex_parts.append("(" + " OR ".join(toks) + ")")
    if ex_parts:
        q = f"{q} NOT ({' OR '.join(ex_parts)})" if q else f"NOT ({' OR '.join(ex_parts)})"
    return q

def _qblast_short(seq: str, *, db: str, email: str, api_key: str|None,
                  hitlist: int, entrez_query: str|None):
    h = NCBIWWW.qblast(program="blastn", database=db, sequence=seq,
                       word_size=7, expect=50,
                       hitlist_size=hitlist, format_type="XML",
                       entrez_query=entrez_query)
    xml = h.read(); h.close()
    # Some servers may return multiple records; parse the first non-empty
    it = NCBIXML.parse(io.StringIO(xml))
    rec = next(it)
    return rec

def _three_prime_tail_len(hsp) -> int:
    """Count trailing '|' in HSP.match as contiguous 3' matches on the query."""
    s = getattr(hsp, "match", "")
    tail = 0
    for c in reversed(s):
        if c == "|": tail += 1
        else: break
    return tail

def _collect_hsps(rec):
    hsps = []
    for aln in rec.alignments:
        sid = getattr(aln, "hit_id", "") or getattr(aln, "title", "")
        for h in aln.hsps:
            ql = int(getattr(h, "query_start", h.query_start))
            qr = int(getattr(h, "query_end",   h.query_end))
            sl = int(getattr(h, "sbjct_start", h.sbjct_start))
            sr = int(getattr(h, "sbjct_end",   h.sbjct_end))
            hsps.append((sid, ql, qr, sl, sr, h))
    return hsps

def _pair_products(f_hsps, r_hsps, size_lo: int, size_hi: int, min_tail: int):
    """Yield product sizes for valid off-targets on same subject & facing inward."""
    for (sidF, qlF, qrF, slF, srF, hF) in f_hsps:
        for (sidR, qlR, qrR, slR, srR, hR) in r_hsps:
            if sidF.split()[0] != sidR.split()[0]:
                continue
            # Geom: forward primer binds 'left', reverse primer binds 'right'
            left_end  = min(srF, slF)  # robust to orientation reporting
            right_beg = max(slR, srR)
            prod = right_beg - left_end + 1
            if not (size_lo <= prod <= size_hi):
                continue
            if _three_prime_tail_len(hF) < min_tail:  # left 3' tail
                continue
            if _three_prime_tail_len(hR) < min_tail:  # right 3' tail
                continue
            yield prod

# ────────── core routine ──────────
def run_specificity(tsv_in: Path, tsv_out: Path, *,
                    email: str, api_key: str|None,
                    db: str, hitlist: int,
                    size_range: tuple[int,int],
                    min_tail: int,
                    entrez_include: str|None,
                    entrez_exclude: str|None,
                    taxid_include: str|None,
                    taxid_exclude: str|None,
                    fast_mode: bool = False,
                    max_primers: int|None = None) -> bool:
    df = pd.read_csv(tsv_in, sep="\t")
    if "status" not in df.columns:
        raise ValueError("Input TSV missing 'status' column from Primer3")

    entrez_q = _entrez_query(entrez_include, entrez_exclude, taxid_include, taxid_exclude)

    # Filter to only check the best primers if max_primers is specified
    if max_primers is not None:
        # Sort by pair_penalty (lower is better) and take the top N
        valid_primers = df[df["status"] == "OK"].copy()
        if len(valid_primers) > max_primers:
            valid_primers = valid_primers.nsmallest(max_primers, 'pair_penalty')
            df = pd.concat([df[df["status"] != "OK"], valid_primers])
    
    # Reduce hitlist size in fast mode
    if fast_mode:
        hitlist = min(hitlist, 50)
        print(f"[specificity] Fast mode: reduced hitlist to {hitlist}", file=sys.stderr)

    out_rows = []
    # 兼容不同列名：老版(window) / 新版(pair_id)
    group_keys = ["seq_id", "window", "pair_index"] if "window" in df.columns else ["seq_id", "pair_id", "pair_index"]
    
    total_to_check = len(df[df["status"] == "OK"])
    checked_count = 0

    for _, grp in df.groupby(group_keys):
        rec = grp.iloc[0]
        if str(rec.get("status","")) != "OK":
            # Keep non-OK primers in output
            out_rows.append(rec.to_dict())
            continue
            
        checked_count += 1
        print(f"[specificity] Checking primer {checked_count}/{total_to_check}...", file=sys.stderr, end='\r')
        left_seq  = str(rec["left_seq"])
        right_seq = str(rec["right_seq"])
        # 右引物在基因组上的结合方向为反向链，查询时用其反向互补，让"3'端"都位于查询末端
        right_query = str(Seq(right_seq).reverse_complement())

        # 单端：3' 端唯一性（统计尾部≥min_tail的 HSP 个数）
        f_rec  = _qblast_short(left_seq,  db=db, email=email, api_key=api_key, hitlist=hitlist, entrez_query=entrez_q)
        r_rec  = _qblast_short(right_query, db=db, email=email, api_key=api_key, hitlist=hitlist, entrez_query=entrez_q)
        f_hsps = _collect_hsps(f_rec)
        r_hsps = _collect_hsps(r_rec)

        left_tail_hits  = sum(1 for *_, h in f_hsps if _three_prime_tail_len(h)  >= min_tail)
        right_tail_hits = sum(1 for *_, h in r_hsps if _three_prime_tail_len(h) >= min_tail)

        # 成对唯一性：同一 subject 且产物长度落在范围内，两端 3' 端都满足
        pair_hits = sum(1 for _ in _pair_products(f_hsps, r_hsps, size_range[0], size_range[1], min_tail))

        # 标志：强制三同时满足
        if left_tail_hits == 0 or right_tail_hits == 0:
            flag = "NO_BIND"
        elif left_tail_hits == 1 and right_tail_hits == 1 and pair_hits == 1:
            flag = "SPECIFIC"
        else:
            flag = "RISKY"

        row = rec.to_dict()
        row.update(dict(
            left_tail_hits=left_tail_hits,
            right_tail_hits=right_tail_hits,
            pair_hits=pair_hits,
            specificity_flag=flag
        ))
        out_rows.append(row)

    print(f"\n[specificity] Completed checking {checked_count} primers -> {tsv_out}", file=sys.stderr)
    out = pd.DataFrame(out_rows)
    _save_results_with_excel(out, tsv_out)
    return True

# ────────── CLI ──────────
def _parse_size_range(s: str)->tuple[int,int]:
    m = re.fullmatch(r"\s*(\d+)\s*-\s*(\d+)\s*", s)
    if not m: raise argparse.ArgumentTypeError("size-range like 90-200")
    a,b = map(int, m.groups()); 
    if a>b: a,b=b,a
    return a,b

def main():
    ap = argparse.ArgumentParser(description="qPCR primer specificity checker (BLAST-based)")
    ap.add_argument("tsv_in",  type=Path)
    ap.add_argument("tsv_out", type=Path)
    ap.add_argument("--email",    required=True, help="NCBI Entrez email")
    ap.add_argument("--api-key",  default=None,  help="NCBI Entrez API key")
    ap.add_argument("--db",       default="nt")
    ap.add_argument("--hitlist",  type=int, default=1000)
    ap.add_argument("--size-range", type=_parse_size_range, default=(90,200))
    ap.add_argument("--min-tail", type=int, default=10, help="min contiguous matches at 3' end")
    # 检索/排除库
    ap.add_argument("--entrez-include", default=None, help="Entrez query to include (e.g. txid9606[Organism])")
    ap.add_argument("--entrez-exclude", default=None, help="Entrez query to exclude")
    ap.add_argument("--taxid-include",  default=None, help="comma separated taxids to include")
    ap.add_argument("--taxid-exclude",  default=None, help="comma separated taxids to exclude")
    # Performance optimization options
    ap.add_argument("--fast-mode", action="store_true", help="Use reduced hitlist size for faster results")
    ap.add_argument("--max-primers", type=int, default=None, help="Only check the top N best primers (by penalty score)")
    args = ap.parse_args()

    ok = run_specificity(args.tsv_in, args.tsv_out,
                         email=args.email, api_key=args.api_key,
                         db=args.db, hitlist=args.hitlist,
                         size_range=args.size_range, min_tail=args.min_tail,
                         entrez_include=args.entrez_include, entrez_exclude=args.entrez_exclude,
                         taxid_include=args.taxid_include,  taxid_exclude=args.taxid_exclude,
                         fast_mode=args.fast_mode, max_primers=args.max_primers)
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[check_specificity] ERROR: {exc}", file=sys.stderr)
        sys.exit(1)