import click, sys
from pathlib import Path
from backend.tasks.mafft_pick_conserved import run_mafft_pick

@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.argument("query_fasta",   type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("blast_xml",     type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("aln_out_fasta", type=click.Path(dir_okay=False, path_type=Path))
@click.argument("bed_out",       type=click.Path(dir_okay=False, path_type=Path))
@click.option("--email",    required=True)
@click.option("--api-key",  default=None)
@click.option("--max-hits", default=100, show_default=True)
@click.option("--threads",  default=4,   show_default=True)
@click.option("--window",   default=20,  show_default=True)
@click.option("--step",     default=1,   show_default=True)
# legacy cutoff keeps name 'identity' for simplicity
@click.option("--identity", default=0.9, show_default=True, help="Acceptance cutoff on chosen metric")
# homology filters
@click.option("--min-qcov",           default=0.7,  show_default=True, help="Min query coverage for BLAST hit")
@click.option("--min-pident",         default=0.8,  show_default=True, help="Min identity for BLAST hit")
@click.option("--min-len",            default=20,   show_default=True)
@click.option("--max-len",            default=10000,show_default=True)
@click.option("--max-N-frac",         default=0.10, show_default=True)
@click.option("--per-species-one/--no-per-species-one", default=True, show_default=True)
@click.option("--downweight-duplicates/--no-downweight-duplicates", default=True, show_default=True)
@click.option("--max-after-filter",   default=200, show_default=True)
# pre-crop
@click.option("--pre-crop/--no-pre-crop", default=True, show_default=True)
@click.option("--pad", default=100, show_default=True, help="Padding around subject HSP union when pre-cropping")
# coverage & metric
@click.option("--col-min-coverage",   default=0.8, show_default=True)
@click.option("--win-min-cov-frac",   default=0.8, show_default=True)
@click.option("--metric", type=click.Choice(["entropy","identity","hybrid"]), default="entropy", show_default=True)
# low-complexity
@click.option("--lcr-filter/--no-lcr-filter", default=True, show_default=True)
@click.option("--lcr-min-entropy-bits", default=1.2, show_default=True)
@click.option("--lcr-max-homopolymer", default=5,   show_default=True)
# merge options
@click.option("--merge/--no-merge", default=True, show_default=True, help="Merge adjacent/overlapping windows before BED output")
@click.option("--merge-gap", type=int, default=0, show_default=True, help="Max gap (bp) to still merge")
@click.option("--merge-score", type=click.Choice(["mean","max","min"]), default="mean", show_default=True)
def cli(query_fasta, blast_xml, aln_out_fasta, bed_out,
        email, api_key, max_hits, threads, window, step, identity,
        min_qcov, min_pident, min_len, max_len, max_n_frac,
        per_species_one, downweight_duplicates, max_after_filter,
        pre_crop, pad,
        col_min_coverage, win_min_cov_frac, metric,
        lcr_filter, lcr_min_entropy_bits, lcr_max_homopolymer,
        merge, merge_gap, merge_score):
    ok = run_mafft_pick(Path(query_fasta), Path(blast_xml),
                        Path(aln_out_fasta), Path(bed_out),
                        email=email, api_key=api_key,
                        max_hits=max_hits, threads=threads,
                        window=window, step=step,
                        identity=identity,
                        min_qcov=min_qcov, min_pident=min_pident,
                        min_len=min_len, max_len=max_len,
                        max_N_frac=max_n_frac,
                        per_species_one=per_species_one,
                        downweight_duplicates=downweight_duplicates,
                        max_after_filter=max_after_filter,
                        pre_crop=pre_crop, pad=pad,
                        col_min_coverage=col_min_coverage,
                        win_min_cov_frac=win_min_cov_frac,
                        metric=metric,
                        lcr_filter=lcr_filter,
                        lcr_min_entropy_bits=lcr_min_entropy_bits,
                        lcr_max_homopolymer=lcr_max_homopolymer,
                        merge=merge, merge_gap=merge_gap, merge_score=merge_score)
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    try:
        cli()
    except Exception as exc:
        print(f"[mafft_pick_conserved] ERROR: {exc}", file=sys.stderr)
        sys.exit(1)