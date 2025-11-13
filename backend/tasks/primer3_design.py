#!/usr/bin/env python3
# scripts/primer3_design.py
"""
run_primer3()  —— 核心函数，可被 GUI / pytest 直接 import。

参数与 CLI 保持一致：
    query_fasta : Path
    windows_bed : Path
    out_tsv     : Path
    mode        : "target" | "include"
    size_range  : str      # "90-180 220-300" ...
    num_return  : int
    ... 其余 Primer3 全局参数（见函数签名）

返回  True/False ；出现异常让调用端捕获。
"""
from __future__ import annotations
from pathlib import Path
from typing import List, Tuple, Dict, Any, Iterable, Optional
import click, sys, re
from Bio import SeqIO
import primer3
import pandas as pd

# ────────────── utilities ──────────────
def eprint(*a, **k): print(*a, file=sys.stderr, **k)

def save_results(data_rows: List[Dict[str, Any]], header: List[str], out_tsv: Path) -> None:
    """Save results to both TSV and Excel formats."""
    # Save TSV
    with out_tsv.open("w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in data_rows:
            fh.write("\t".join(str(row.get(k, "")) for k in header) + "\n")
    
    # Save Excel
    excel_path = out_tsv.with_suffix('.xlsx')
    try:
        df = pd.DataFrame(data_rows, columns=header)
        with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
            df.to_excel(writer, sheet_name='Primer_Results', index=False)
        eprint(f"[primer3] Excel output saved to: {excel_path}")
    except Exception as e:
        eprint(f"[primer3] Warning: Failed to save Excel file: {e}")
        eprint("[primer3] TSV file saved successfully, continuing...")

def load_template(fa: Path) -> tuple[str, str]:
    rec = next(SeqIO.parse(str(fa), "fasta"))
    return rec.id, str(rec.seq).upper()

def parse_bed(bed: Path, seq_id: str, max_records: Optional[int] = None) -> List[Tuple[int,int,str,int]]:
    """Return [(start,end,name,score)] for matching seq_id (0-based, half-open)."""
    out: List[Tuple[int,int,str,int]] = []
    with open(bed) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip(): continue
            chrom, s, e, *rest = ln.rstrip().split("\t")
            if chrom != seq_id: continue
            name  = rest[0] if rest else f"win{len(out)+1}"
            score = int(rest[1]) if len(rest) >= 2 and str(rest[1]).isdigit() else 0
            out.append((int(s), int(e), name, score))
            if max_records and len(out) >= max_records: break
    # ensure sorted
    out.sort(key=lambda x: (x[0], x[1]))
    return out

def parse_ranges(spec: Optional[str]) -> List[Tuple[int,int]]:
    """Parse '100-400 800-900' → [(100,400),(800,900)] as half-open."""
    if not spec: return []
    out: List[Tuple[int,int]] = []
    for tok in spec.replace(",", " ").split():
        m = re.match(r"^(\d+)-(\d+)$", tok.strip())
        if not m:
            raise ValueError(f"Bad range token: {tok}")
        a, b = map(int, m.groups())
        if a == b: continue
        s, e = (a, b) if a < b else (b, a)
        out.append((s, e))
    out.sort()
    return out

def merge_intervals(spans: Iterable[Tuple[int,int]]) -> List[Tuple[int,int]]:
    """Merge overlapping/adjacent half-open intervals."""
    xs = sorted(spans)
    if not xs: return []
    out = []
    cs, ce = xs[0]
    for s, e in xs[1:]:
        if s <= ce:  # overlap or touch
            ce = max(ce, e)
        else:
            out.append((cs, ce))
            cs, ce = s, e
    out.append((cs, ce))
    return out

def intersect(a: Tuple[int,int], b: Tuple[int,int]) -> Optional[Tuple[int,int]]:
    s = max(a[0], b[0]); e = min(a[1], b[1])
    return (s, e) if e > s else None

def validate_intersection_lengths(L_allowed: List[Tuple[int,int]], 
                                  R_allowed: List[Tuple[int,int]], 
                                  min_primer_size: int = 18) -> Tuple[bool, str]:
    """
    Validate that intersection regions are long enough for primer design.
    Returns (is_valid, error_message).
    """
    # Check left regions
    if L_allowed:
        max_left_len = max(end - start for start, end in L_allowed)
        if max_left_len < min_primer_size:
            return False, (f"Left primer regions too short after intersection with conserved windows. "
                          f"Longest available: {max_left_len}bp, minimum needed: {min_primer_size}bp.")
    
    # Check right regions  
    if R_allowed:
        max_right_len = max(end - start for start, end in R_allowed)
        if max_right_len < min_primer_size:
            return False, (f"Right primer regions too short after intersection with conserved windows. "
                          f"Longest available: {max_right_len}bp, minimum needed: {min_primer_size}bp.")
    
    return True, ""

class InsufficientRegionError(Exception):
    """Exception raised when user regions intersected with conserved windows are too short."""
    def __init__(self, message: str, use_conserved_option: bool = True):
        self.message = message
        self.use_conserved_option = use_conserved_option
        super().__init__(message)

def parse_size_range(spec: str) -> List[List[int]]:
    """Primer3 expects [[lo,hi], ...]"""
    spans = []
    for tok in spec.replace(",", " ").split():
        m = re.match(r"^(\d+)-(\d+)$", tok.strip())
        if not m: raise ValueError(f"Bad size-range token: {tok}")
        lo, hi = sorted(map(int, m.groups()))
        spans.append([lo, hi])
    if not spans: raise ValueError("Empty PRIMER_PRODUCT_SIZE_RANGE")
    return spans

def design_with_ok_region(template: str,
                          ok_quad: Tuple[int,int,int,int],
                          p3: Dict[str, Any],
                          tag: str) -> Dict[str, Any]:
    """
    Call primer3 with a single OK-REGION quad (left_start,len,right_start,len).
    We DO NOT set SEQUENCE_INCLUDED_REGION here; the quad already constrains both primers.
    """
    ls, ll, rs, rl = ok_quad
    ok_str = f"{ls},{ll},{rs},{rl}"
    seq_args = dict(SEQUENCE_ID=tag, SEQUENCE_TEMPLATE=template)
    # Strictly follow the manual: a semicolon-separated string of quads.
    p3_local = dict(p3)
    p3_local["SEQUENCE_PRIMER_PAIR_OK_REGION_LIST"] = ok_str
    return primer3.designPrimers(seq_args, p3_local)

def collect_pairs(res: Dict[str, Any], meta: Dict[str, Any]) -> List[Dict[str, Any]]:
    out = []
    n = res.get("PRIMER_PAIR_NUM_RETURNED", 0) or 0
    if n == 0:
        meta.update(status="NO_PRIMER_FOUND",
                    explain=res.get("PRIMER_ERROR", "") or res.get("PRIMER_LEFT_EXPLAIN", ""))
        out.append(meta)
        return out
    for i in range(n):
        row = dict(meta,
                   status="OK",
                   pair_index=i,
                   product_size = res.get(f"PRIMER_PAIR_{i}_PRODUCT_SIZE",""),
                   pair_penalty = res.get(f"PRIMER_PAIR_{i}_PENALTY",""),
                   left_seq     = res.get(f"PRIMER_LEFT_{i}_SEQUENCE",""),
                   left_start   = (res.get(f"PRIMER_LEFT_{i}") or [None,None])[0],
                   left_len     = (res.get(f"PRIMER_LEFT_{i}") or [None,None])[1],
                   left_tm      = res.get(f"PRIMER_LEFT_{i}_TM",""),
                   left_gc      = res.get(f"PRIMER_LEFT_{i}_GC_PERCENT",""),
                   right_seq    = res.get(f"PRIMER_RIGHT_{i}_SEQUENCE",""),
                   right_start  = (res.get(f"PRIMER_RIGHT_{i}") or [None,None])[0],
                   right_len    = (res.get(f"PRIMER_RIGHT_{i}") or [None,None])[1],
                   right_tm     = res.get(f"PRIMER_RIGHT_{i}_TM",""),
                   right_gc     = res.get(f"PRIMER_RIGHT_{i}_GC_PERCENT",""),
                   any_th       = res.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH",""),
                   end_th       = res.get(f"PRIMER_PAIR_{i}_COMPL_END_TH",""),
                   explain      = res.get("PRIMER_LEFT_EXPLAIN",""))
        out.append(row)
    return out

# ────────────── core runner ──────────────
def run_primer3(query_fasta: Path,
                windows_bed: Path,
                out_tsv: Path,
                *,
                # NEW: control whether to use conserved windows
                use_conserved_windows: bool = True,
                # legacy mode kept for backward compatibility but not used in pairwise-OK flow
                mode: str = "include",
                # deprecated single-range; kept for backward compatibility
                bind_range: Optional[str] = None,
                # NEW: split binding regions
                left_bind: Optional[str]  = None,
                right_bind: Optional[str] = None,
                # primer3 knobs
                size_range: str = "90-180",
                num_return: int = 5,
                opt_size: int = 20,
                min_size: int = 18,
                max_size: int = 27,
                opt_tm: float = 60.0,
                min_tm: float = 57.0,
                max_tm: float = 63.0,
                min_gc: float = 35.0,
                max_gc: float = 65.0,
                gc_clamp: int = 0,
                max_polyx: int = 4,
                salt_monovalent: float = 50.0,
                salt_divalent: float  = 1.5,
                dntp_conc: float      = 0.6,
                max_self_any_th: float = 45.0,
                max_self_end_th: float = 35.0,
                max_hairpin_th: float  = 24.0,
                max_records: int       = 10_000) -> bool:

    seq_id, template = load_template(query_fasta)
    wins = parse_bed(windows_bed, seq_id, max_records=max_records)
    if not wins:
        raise ValueError(f"No windows for {seq_id} in {windows_bed}")

    # merge conserved windows to get the union CONS (still half-open)
    # If use_conserved_windows is False, use the entire sequence
    if use_conserved_windows:
        CONS = merge_intervals((s,e) for (s,e,_,_) in wins)
    else:
        # Use entire sequence as available region
        CONS = [(0, len(template))]
        eprint(f"[primer3] Not using conserved windows - using entire sequence length: {len(template)}bp")

    # parse user binding regions
    lefts  = parse_ranges(left_bind)
    rights = parse_ranges(right_bind)

    # If user still uses the old single bind_range, intersect CONS with it
    # and later fall back to per-interval target/include mode (legacy path).
    binds  = parse_ranges(bind_range)

    # Build Primer3 global params
    size_spans = parse_size_range(size_range)
    p3 = {
        "PRIMER_OPT_SIZE": opt_size, "PRIMER_MIN_SIZE": min_size, "PRIMER_MAX_SIZE": max_size,
        "PRIMER_OPT_TM": opt_tm,     "PRIMER_MIN_TM": min_tm,     "PRIMER_MAX_TM": max_tm,
        "PRIMER_MIN_GC": min_gc,     "PRIMER_MAX_GC": max_gc,     "PRIMER_GC_CLAMP": gc_clamp,
        "PRIMER_MAX_POLY_X": max_polyx, "PRIMER_NUM_RETURN": num_return,
        "PRIMER_PRODUCT_SIZE_RANGE": size_spans,
        "PRIMER_SALT_MONOVALENT": salt_monovalent, "PRIMER_SALT_DIVALENT": salt_divalent,
        "PRIMER_DNTP_CONC": dntp_conc,
        "PRIMER_MAX_SELF_ANY_TH": max_self_any_th,
        "PRIMER_MAX_SELF_END_TH": max_self_end_th,
        "PRIMER_MAX_HAIRPIN_TH": max_hairpin_th,
        "PRIMER_EXPLAIN_FLAG": 1, "PRIMER_PICK_ANYWAY": 0,
    }

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "seq_id","mode","pair_id",
        "left_ok_start","left_ok_len","right_ok_start","right_ok_len",
        "status","pair_index","product_size","pair_penalty",
        "left_seq","left_start","left_len","left_tm","left_gc",
        "right_seq","right_start","right_len","right_tm","right_gc",
        "any_th","end_th","explain"
    ]
    
    # Collect all results in memory before saving
    all_results = []

    # ── NEW PRIMARY FLOW: pairwise OK-REGION over (CONS ∩ Left) × (CONS ∩ Right)
    if lefts or rights:
        # 1) Intersect CONS with Left/Right sets to keep primers inside conserved bases
        L_allowed: List[Tuple[int,int]] = []
        R_allowed: List[Tuple[int,int]] = []
        for c in CONS:
            for L in (lefts or [(-1,-1)]):
                if L[0] < 0: continue
                inter = intersect(c, L)
                if inter: L_allowed.append(inter)
            for R in (rights or [(-1,-1)]):
                if R[0] < 0: continue
                inter = intersect(c, R)
                if inter: R_allowed.append(inter)

        # merge overlaps in each side
        L_allowed = merge_intervals(L_allowed)
        R_allowed = merge_intervals(R_allowed)

        if not L_allowed and not R_allowed:
            if use_conserved_windows:
                raise InsufficientRegionError(
                    "No allowed regions after intersecting conserved windows with Left/Right binding ranges.\n"
                    "You can either:\n"
                    "1. Adjust your primer binding regions to overlap with conserved windows\n"
                    "2. Choose to not use conserved windows (design primers anywhere in your regions)", 
                    use_conserved_option=True)
            else:
                raise ValueError("No allowed regions from Left/Right binding ranges.")

        # Validate intersection lengths if using conserved windows
        if use_conserved_windows:
            is_valid, error_msg = validate_intersection_lengths(L_allowed, R_allowed, min_size)
            if not is_valid:
                full_msg = (f"{error_msg}\n\n"
                           f"You can either:\n"
                           f"1. Adjust your primer binding regions to have better overlap with conserved windows\n"
                           f"2. Choose to not use conserved windows (design primers anywhere in your regions)")
                raise InsufficientRegionError(full_msg, use_conserved_option=True)

        # 2) Iterate Cartesian product; build a single OK quad per call
        pair_id = 0
        calls = 0
        for (ls, le) in (L_allowed or [(-1,-1)]):
            for (rs, re) in (R_allowed or [(-1,-1)]):
                # If one side is missing, we still allow the other; but typically both are provided.
                l_ok = (ls, le) if ls >= 0 else None
                r_ok = (rs, re) if rs >= 0 else None

                # Skip if both missing (shouldn't happen)
                if l_ok is None and r_ok is None:
                    continue

                # Convert to Primer3 start,length
                if l_ok is None:
                    lstart, llen = -1, -1
                else:
                    lstart, llen = l_ok[0], max(1, l_ok[1]-l_ok[0])

                if r_ok is None:
                    rstart, rlen = -1, -1
                else:
                    rstart, rlen = r_ok[0], max(1, r_ok[1]-r_ok[0])

                # Rough geometry sanity: if both present and right wholly left of left, skip
                if (lstart >= 0 and rstart >= 0) and (rstart + rlen <= lstart):
                    continue

                ok_quad = (lstart, llen, rstart, rlen)
                pair_id += 1
                calls += 1
                try:
                    res = design_with_ok_region(template, ok_quad, p3, f"{seq_id}_pair{pair_id}")
                    rows = collect_pairs(res, dict(
                        seq_id=seq_id, mode="pairwise-ok", pair_id=pair_id,
                        left_ok_start=lstart, left_ok_len=llen,
                        right_ok_start=rstart, right_ok_len=rlen
                    ))
                except Exception as ex:
                    rows = [dict(
                        seq_id=seq_id, mode="pairwise-ok", pair_id=pair_id,
                        left_ok_start=lstart, left_ok_len=llen,
                        right_ok_start=rstart, right_ok_len=rlen,
                        status="ERROR", pair_index="", product_size="",
                        pair_penalty="", left_seq="", left_start="",
                        left_len="", left_tm="", left_gc="",
                        right_seq="", right_start="", right_len="",
                        right_tm="", right_gc="", any_th="", end_th="",
                        explain=str(ex)
                    )]
                all_results.extend(rows)

        save_results(all_results, header, out_tsv)
        eprint(f"[primer3] pairwise-ok done: calls={calls} → {out_tsv}")
        return True

    # ── LEGACY FLOW (no Left/Right provided):
    # (A) If bind_range is given: intersect CONS with it and use 'mode'
    intervals: List[Tuple[int,int,str,int]] = []
    if binds:
        for s,e,name,score in wins:
            for br in binds:
                inter = intersect((s,e), br)
                if inter:
                    is_, ie_ = inter
                    subname  = f"{name}[{is_}-{ie_}]"
                    intervals.append((is_, ie_, subname, score))
        if not intervals:
            raise ValueError("No intersection between bind-range and conserved windows; "
                             "relax thresholds or adjust bind-range.")
    else:
        intervals = [(s,e,name,score) for s,e,name,score in wins]

    # (B) Per-interval legacy design: include/target
    for s,e,name,score in intervals:
        length = e - s
        seq_args = dict(SEQUENCE_ID=f"{seq_id}_{name}", SEQUENCE_TEMPLATE=template)
        if mode == "target":
            seq_args["SEQUENCE_TARGET"] = [s, length]
        else:  # include
            seq_args["SEQUENCE_INCLUDED_REGION"] = [s, length]

        try:
            res  = primer3.designPrimers(seq_args, p3)
            rows = collect_pairs(res, dict(
                seq_id=seq_id, mode=mode, pair_id=name,
                left_ok_start="", left_ok_len="", right_ok_start="", right_ok_len=""
            ))
        except Exception as ex:
            rows=[dict(
                seq_id=seq_id, mode=mode, pair_id=name,
                left_ok_start="", left_ok_len="", right_ok_start="", right_ok_len="",
                status="ERROR", pair_index="", product_size="", pair_penalty="",
                left_seq="", left_start="", left_len="", left_tm="", left_gc="",
                right_seq="", right_start="", right_len="", right_tm="", right_gc="",
                any_th="", end_th="", explain=str(ex)
            )]
        all_results.extend(rows)

    save_results(all_results, header, out_tsv)
    eprint(f"[primer3] legacy flow done → {out_tsv}")
    return True
