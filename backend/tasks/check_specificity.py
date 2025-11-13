#!/usr/bin/env python3
# scripts/check_specificity.py
"""
run_specificity()  —— 读取 primer*.raw.tsv，调用 NCBI qBLAST
检查每对引物的体外 off-target，输出带 flag 的 *.specificity.tsv
"""

from __future__ import annotations
from pathlib import Path
import sys, io
import pandas as pd
from Bio.Blast import NCBIWWW, NCBIXML
from Bio.SeqUtils import MeltingTemp as mt          # 预留：若要精细计算 Tm_off
from Bio.Seq import Seq

# ────────── 内部工具 ──────────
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

def _blast_short(seq: str, *, db: str, email: str, api_key: str | None, hitlist: int):
    h = NCBIWWW.qblast("blastn", db, seq,
                       task="blastn-short", word_size=7,
                       expect=10, hitlist_size=hitlist,
                       format_type="XML", api_key=api_key)
    xml = h.read(); h.close()
    return NCBIXML.read(io.StringIO(xml))

def _three_prime_ok(hsp, min_tail=10):
    # 统计 HSP.query 与 HSP.match 末端连续配对碱基数
    tail = 0
    for c in reversed(hsp.match):
        if c == "|": tail += 1
        else: break
    return tail >= min_tail, tail

def _evaluate_pair(f_hits, r_hits, size_range=(90,200), min_tail=10):
    """在同一条 subject 上找满足产物长度 & 3' 端匹配的组合"""
    for fh in f_hits:
        for rh in r_hits:
            if fh.hit_id.split()[0] != rh.hit_id.split()[0]:
                continue
            if fh.sbjct_end >= rh.sbjct_start:        # 需相向
                continue
            prod = rh.sbjct_start - fh.sbjct_end + 1
            if not(size_range[0] <= prod <= size_range[1]):
                continue
            if not (_three_prime_ok(fh, min_tail)[0] and _three_prime_ok(rh, min_tail)[0]):
                continue
            yield prod

# ────────── 核心 API ──────────
def run_specificity(tsv_in: Path | str,
                    tsv_out: Path | str,
                    *,
                    email: str,
                    api_key: str | None = None,
                    db: str         = "nt",
                    hitlist: int    = 500,
                    size_range: tuple[int,int] = (90,200),
                    min_tail: int   = 10,
                    # Add optimization options
                    fast_mode: bool = False,
                    max_primers_to_check: int | None = None) -> bool:
    """
    Parameters
    ----------
    tsv_in  : primer::<sample>.raw.tsv
    tsv_out : primer::<sample>.specificity.tsv
    """

    df = pd.read_csv(tsv_in, sep="\t")
    rows = []
    
    # Filter to only check the best primers if max_primers_to_check is specified
    if max_primers_to_check is not None:
        # Sort by pair_penalty (lower is better) and take the top N
        valid_primers = df[df["status"] == "OK"].copy()
        if len(valid_primers) > max_primers_to_check:
            valid_primers = valid_primers.nsmallest(max_primers_to_check, 'pair_penalty')
            df = pd.concat([df[df["status"] != "OK"], valid_primers])
    
    # Reduce hitlist size in fast mode
    if fast_mode:
        hitlist = min(hitlist, 50)
    
    checked_count = 0
    total_to_check = len(df[df["status"] == "OK"])
    
    # Choose groupby columns based on what's available
    if "pair_id" in df.columns:
        group_cols = ["seq_id","pair_id","pair_index"]
    else:
        group_cols = ["seq_id","window","pair_index"]
    
    for _, g in df.groupby(group_cols):
        rec = g.iloc[0]
        if rec["status"] != "OK":         # 只对成功设计的引物做特异性检查
            rows.append(rec.to_dict())  # Keep non-OK primers in output
            continue

        checked_count += 1
        print(f"[specificity] Checking primer {checked_count}/{total_to_check}...", file=sys.stderr, end='\r')

        left  = rec["left_seq"]
        right = str(Seq(rec["right_seq"]).reverse_complement())

        f_hits = _blast_short(left,  db=db, email=email, api_key=api_key, hitlist=hitlist)
        r_hits = _blast_short(right, db=db, email=email, api_key=api_key, hitlist=hitlist)

        f_hsps = [hsp for aln in f_hits.alignments for hsp in aln.hsps]
        r_hsps = [hsp for aln in r_hits.alignments for hsp in aln.hsps]

        offs   = list(_evaluate_pair(f_hsps, r_hsps,
                                     size_range=size_range,
                                     min_tail=min_tail))
        rows.append({
            **rec.to_dict(),
            "offtarget_count": len(offs),
            "flag": ("SPECIFIC" if len(offs) == 1 else
                     "RISKY"     if len(offs) > 1  else
                     "NO_BIND")
        })

    print(f"\n[specificity] Completed checking {checked_count} primers", file=sys.stderr)
    result_df = pd.DataFrame(rows)
    _save_results_with_excel(result_df, tsv_out)
    return True

