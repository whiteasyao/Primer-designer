import click, sys
from pathlib import Path
from backend.tasks.remote_blast import run_qblast

@click.command(context_settings={'help_option_names':['-h','--help']})
@click.argument('fasta_in', type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument('xml_out', type=click.Path(dir_okay=False, path_type=Path))
@click.option('--email', required=True)
@click.option('--api-key', default=None)
@click.option('--program', default='blastn')
@click.option('--db', default='nt')
@click.option('--task', default='megablast', show_default=True)
@click.option('--hitlist-size', default=500, show_default=True)
@click.option('--evalue', 'expect', default=1e-5, show_default=True)
@click.option('--entrez-query', default=None)
@click.option('--no-cache', is_flag=True)
def cli(fasta_in, xml_out, email, api_key, program, db, task, hitlist_size, expect, entrez_query, no_cache):
    ok=run_qblast(fasta_in, xml_out, email=email, api_key=api_key, program=program, db=db,
                  task=task, hitlist=hitlist_size, expect=expect, entrez=entrez_query,
                  no_cache=no_cache)
    sys.exit(0 if ok else 1)

if __name__=='__main__':
    try:
        cli()
    except Exception as e:
        print(f"[remote_blast] ERROR: {e}", file=sys.stderr)
        sys.exit(1)
