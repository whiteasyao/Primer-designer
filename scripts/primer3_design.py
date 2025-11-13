import click, sys
from pathlib import Path
from backend.tasks.primer3_design import run_primer3

# —— Click 选项保持与原 main() 一致（省略注释） ——
@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.argument("query_fasta",  type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("windows_bed",  type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("out_tsv",      type=click.Path(dir_okay=False, path_type=Path))
@click.option("--mode",           type=click.Choice(["target","include"]), default="include", show_default=True,
              help="Used only in legacy per-window flow; ignored in pairwise Left/Right flow.")
@click.option("--bind-range",     default=None, help="(Legacy) allowed region(s) on query, e.g. '100-400 800-900'")
@click.option("--left-bind",      default=None, help="Left primer binding region(s), e.g. '0-1256 2000-2200'")
@click.option("--right-bind",     default=None, help="Right primer binding region(s), e.g. '1356-3156'")
@click.option("--use-conserved-windows/--no-use-conserved-windows", default=True, show_default=True, 
              help="Whether to restrict primers to conserved windows from MAFFT analysis")
@click.option("--size-range",     default="90-180", show_default=True)
@click.option("--num-return",     default=5, show_default=True)
@click.option("--opt-size",       default=20, show_default=True)
@click.option("--min-size",       default=18, show_default=True)
@click.option("--max-size",       default=27, show_default=True)
@click.option("--opt-tm",         default=60.0, show_default=True)
@click.option("--min-tm",         default=57.0, show_default=True)
@click.option("--max-tm",         default=63.0, show_default=True)
@click.option("--min-gc",         default=35.0, show_default=True)
@click.option("--max-gc",         default=65.0, show_default=True)
@click.option("--gc-clamp",       default=0, show_default=True)
@click.option("--max-polyx",      default=4, show_default=True)
@click.option("--salt-monovalent", default=50.0, show_default=True)
@click.option("--salt-divalent",   default=1.5, show_default=True)
@click.option("--dntp-conc",       default=0.6, show_default=True)
@click.option("--max-self-any-th", default=45.0, show_default=True)
@click.option("--max-self-end-th", default=35.0, show_default=True)
@click.option("--max-hairpin-th",  default=24.0, show_default=True)
@click.option("--max-records",     default=10000, show_default=True)
def cli(**kw):
    ok = run_primer3(**kw)
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    try:
        cli()
    except Exception as exc:
        print(f"[primer3_design] ERROR: {exc}", file=sys.stderr)
        sys.exit(1)