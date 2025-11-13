#!/usr/bin/env python3
# scripts/remote_blast.py
from __future__ import annotations
from pathlib import Path
import io, hashlib, sys
from typing import Any
from Bio import SeqIO, Entrez
from Bio.Blast import NCBIWWW
from diskcache import Cache
from tenacity import retry, wait_exponential, stop_after_attempt, retry_if_exception_type

MAX_Q = 10_000
CACHE_DIR = Path.home()/".cache"/"primer_remote_blast"

class TransientNCBIError(RuntimeError):
    pass

def _sha(seq:str, **k:Any):
    h=hashlib.sha1(); h.update(seq.encode())
    for kk in sorted(k): h.update(f"|{kk}={k[kk]}".encode())
    return h.hexdigest()

def _read_one(fp:Path):
    recs=list(SeqIO.parse(str(fp),"fasta"))
    if len(recs)!=1: raise ValueError(f"{fp}: expect 1 record")
    if len(recs[0].seq)>MAX_Q: raise ValueError(f"query>{MAX_Q}bp")
    return recs[0]

@retry(reraise=True, wait=wait_exponential(multiplier=2,max=60), stop=stop_after_attempt(6),
       retry=retry_if_exception_type(TransientNCBIError))
def _qblast(seq:str, *, email:str, api_key:str|None, program:str, db:str,
            task:str, hitlist:int, expect:float, entrez:str|None):
    Entrez.email=email; Entrez.api_key=api_key
    # Map task to qblast args (qblast has a boolean "megablast")
    megablast = (task.lower()=="megablast")
    try:
        h=NCBIWWW.qblast(program, db, seq,
                         hitlist_size=hitlist,
                         expect=expect,
                         entrez_query=entrez or None,
                         format_type="XML",
                         megablast=megablast)
        xml=h.read(); h.close()
    except Exception as e:
        raise TransientNCBIError(str(e)) from e
    if xml.lstrip().startswith("<!DOCTYPE html") or "Status=FAILED" in xml:
        raise TransientNCBIError("NCBI returned error page")
    return xml

def run_qblast(fasta_in:Path|str, xml_out:Path|str, *, email:str, api_key:str|None=None,
               program:str="blastn", db:str="nt", task:str="megablast", hitlist:int=500,
               expect:float=1e-5, entrez:str|None=None, no_cache:bool=False)->bool:
    try:
        fasta_in, xml_out = Path(fasta_in), Path(xml_out)
        print(f"[remote_blast] Processing {fasta_in} -> {xml_out}", file=sys.stderr)
        rec=_read_one(fasta_in); seq=str(rec.seq).upper()
        print(f"[remote_blast] Sequence length: {len(seq)} bp", file=sys.stderr)
        
        cache=Cache(str(CACHE_DIR))
        key=_sha(seq,program=program,db=db,task=task,hitlist=hitlist,expect=expect,entrez=entrez or "")
        
        if not no_cache and key in cache:
            xml=cache[key]
            print("[remote_blast] cache hit", file=sys.stderr)
        else:
            print("[remote_blast] cache miss - running BLAST...", file=sys.stderr)
            xml=_qblast(seq,email=email,api_key=api_key,program=program,db=db,task=task,
                        hitlist=hitlist,expect=expect,entrez=entrez)
            cache[key]=xml
            print("[remote_blast] BLAST completed, result cached", file=sys.stderr)
        
        cache.close()  # Always close cache
        xml_out.parent.mkdir(parents=True, exist_ok=True)
        xml_out.write_text(xml, encoding='utf-8')
        print(f"[remote_blast] XML written to {xml_out}", file=sys.stderr)
        return True
    except Exception as e:
        print(f"[remote_blast] ERROR: {e}", file=sys.stderr)
        raise