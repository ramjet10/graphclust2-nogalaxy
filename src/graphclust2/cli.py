"""Command-line interface — ``graphclust2 run INPUT_FASTA -o OUTDIR``.

Wires :func:`graphclust2.pipeline.run_pipeline` to a click CLI.  All options
map onto :class:`graphclust2.pipeline.PipelineParams`; the defaults are the
shipped GraphClust-2 workflow values (see the module docstring there).
"""

from __future__ import annotations

from pathlib import Path

import click

from .pipeline import PipelineParams, run_pipeline
from .utils import setup_logging

__all__ = ["main"]


def _version() -> str:
    try:
        from importlib.metadata import version

        return version("graphclust2")
    except Exception:  # pragma: no cover - not installed as a distribution
        return "0.1.0"


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(_version(), prog_name="graphclust2")
def main() -> None:
    """GraphClust-2: RNA structural clustering (Galaxy-free recreation)."""


@main.command()
@click.argument("input_fasta", metavar="INPUT_FASTA",
              type=click.Path(exists=True, dir_okay=False, resolve_path=True))
@click.option("-o", "--outdir", type=click.Path(file_okay=False,
              resolve_path=True), default=Path("results"), show_default=True,
              help="Output directory (created if missing).")
@click.option("--rounds", type=int, default=1, show_default=True,
              help="Number of clustering rounds (1-3; rounds 2/3 refine "
                   "round 1's clusters with blacklists).")
@click.option("--flavor", type=click.Choice(["rnafold", "rnashapes"]),
              default="rnafold", show_default=True,
              help="Structure-encoding flavor: 'rnafold' = MFE structures "
                   "(all shipped GraphClust workflows); 'rnashapes' = shape "
                   "suboptimal structures (RNAshapes).")
@click.option("--force", is_flag=True, default=False,
              help="Redo every stage, ignoring resume markers.")
@click.option("--r2r/--no-r2r", "r2r", default=True, show_default=True,
              help="Produce per-final-cluster R2R consensus diagrams "
                   "(OUTDIR/r2r/*.svg).")
@click.option("--r2r-legend/--no-r2r-legend", "r2r_legend", default=False,
              show_default=True,
              help="Append a pipeline-generated colour legend to each R2R "
                   "SVG (identity / presence / covariation channels, "
                   "SVG output only).")
@click.option("--network/--no-network", "network", default=True,
              show_default=True,
              help="Produce the RNA/cluster relatedness network "
                   "(OUTDIR/network/: GraphML + Cytoscape-friendly edge and "
                   "node CSV tables + stats).")
@click.option("--summary/--no-summary", "summary", default=True,
              show_default=True,
              help="Combine all R2R cluster diagrams into one A4-portrait "
                   "sheet with a single shared legend "
                   "(OUTDIR/summary/summary.svg).")
@click.option("--captions/--no-captions", "captions", default=True,
              show_default=True,
              help="Annotate each cluster diagram with a stats caption next "
                   "to the title (members, models, cmsearch evidence, member "
                   "MFE, conserved/covariation columns).")
@click.option("--jobs", type=int, default=1, show_default=True, metavar="N",
              help="Intra-stage parallelism per candidate cluster: LocARNA "
                   "subtree alignments, cmcalibrate CPUs, RNAshapes calls "
                   "(rnashapes flavor) and RNAfold threads.")
@click.option("--cluster-jobs", type=int, default=1, show_default=True,
              metavar="N",
              help="Number of candidate clusters refined concurrently "
                   "(LocARNA -> cmfinder -> Infernal) and R2R diagrams drawn "
                   "in parallel. 1 = serial (default). Rule of thumb: "
                   "cluster-jobs * jobs <= CPU count.")
@click.option("--knn", type=int, default=10, show_default=True,
              help="Neighbourhood size per candidate cluster.")
@click.option("--max-length", type=int, default=None, metavar="NT",
              help="Preprocessing window size (workflow default: 250).")
@click.option("--win-shift", type=int, default=None, metavar="PCT",
              help="Preprocessing window shift in percent (workflow "
                   "default: 70).")
@click.option("--gap-value", default=None, metavar="FLOAT",
              help="cmfinder gap-open penalty '--g' value (workflow "
                   "default: 1.0; MotifFinder uses 0.9).")
@click.option("-v", "--verbose", is_flag=True, default=False,
              help="Debug logging.")
def run(
    input_fasta: str,
    outdir: str,
    rounds: int,
    flavor: str,
    force: bool,
    r2r: bool,
    r2r_legend: bool,
    network: bool,
    summary: bool,
    captions: bool,
    jobs: int,
    cluster_jobs: int,
    knn: int,
    max_length: int | None,
    win_shift: int | None,
    gap_value: str | None,
    verbose: bool,
) -> None:
    """Cluster the RNA sequences in INPUT_FASTA into OUTDIR.

    Stages: preprocessing -> structure encoding -> gSpan -> NSPDK sparse
    vectors -> candidate clustering -> LocARNA/CMfinder/Infernal refinement
    per candidate cluster -> collection -> R2R consensus diagrams ->
    relatedness network (GraphML) -> one-page A4 summary sheet.  Existing
    stage outputs are resumed automatically (use --force to redo).
    """
    setup_logging(verbose)
    params = PipelineParams(
        rounds=rounds,
        flavor=flavor,
        force=force,
        r2r=r2r,
        network=network,
        summary=summary,
        captions=captions,
        jobs=jobs,
        cluster_jobs=cluster_jobs,
        knn=knn,
    )
    if max_length is not None:
        params.preprocess.max_length = max_length
    if win_shift is not None:
        params.preprocess.win_shift = win_shift
    if gap_value is not None:
        params.cmfinder_gap_value = gap_value
    params.r2r_params.add_legend = r2r_legend

    try:
        result = run_pipeline(input_fasta, outdir, params)
    except (RuntimeError, FileNotFoundError) as exc:
        raise click.ClickException(str(exc)) from exc

    # ---- summary ----------------------------------------------------------
    click.echo("")
    click.echo("=" * 71)
    click.echo(" GraphClust-2 run complete")
    click.echo("=" * 71)
    click.echo(f" output directory : {result.outdir}")
    click.echo(f" rounds executed  : {len(result.rounds)}"
               + (f" (stopped: {result.stop_reason})" if result.stop_reason else ""))
    for rr in result.rounds:
        line = (f"   round {rr.ci}: {rr.num_candidates} candidate cluster(s), "
                f"{rr.n_models} model(s) built")
        if rr.skipped_clusters:
            line += f", {len(rr.skipped_clusters)} skipped (no LocARNA model)"
        click.echo(line)
    if result.final_collection is not None:
        click.echo(f" final clusters   : {result.final_collection.n_clusters}")
        click.echo(f" collection       : {result.final_collection.results_dir}")
    else:
        click.echo(" final clusters   : 0 (no models built)")
    if result.r2r is not None:
        click.echo(f" r2r diagrams     : {result.r2r.n_ok}/{len(result.r2r.results)} "
                   f"-> {result.r2r.outdir}")
    if result.network is not None:
        click.echo(f" network          : {result.network.n_rna_nodes} RNA + "
                   f"{result.network.n_cluster_nodes} cluster nodes, "
                   f"{result.network.n_edges} edges -> {result.network.graphml}")
    if result.summary is not None:
        click.echo(f" summary sheet    : {result.summary}")
    click.echo("=" * 71)