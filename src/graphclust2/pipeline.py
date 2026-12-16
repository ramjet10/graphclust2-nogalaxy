"""End-to-end pipeline orchestrator — wires every GraphClust-2 stage together.

Data flow (port of ``reference/GraphClust-2/workflows/GraphClust_main_1r.ga``
and its ``_2r``/``_3r`` round-chained variants):

::

    input.fa
      └─ preprocess ──────────────► PREPROC/  (data.fasta, data.names, data.map,
      │                              data.fasta.scan, data.locations)
      ├─ [rnafold] ───────────────► GSPAN/data.fasta.fold
      ├─ gspan (fold | rnashapes) ► GSPAN/*.group.gspan.bz2
      ├─ sparseVect ──────────────► SVECTOR/data.svector
      └─ per round ci = 1..rounds:
           candidateClusters(ci) ─► NSPDK/ci/  (fast_cluster, fast_cluster_sim)
           preMlocarna(ci) ───────► CLUSTER/   ({ci}.{i}.center.fa, .tree,
           │                                   .matrix.tree, .cmfinder.fa,
           │                                   .model.tree.fa)
           per candidate cluster:
             locarna ─────────────► LOCARNA/ci.i/MODEL/best_subtree.aln
             cmfinder ────────────► CMFINDER/ci.i/model.cmfinder.stk
             cmbuild+calibrate+
             cmsearch ────────────► INFERNAL/ci.i/ (model.cmfinder.cm,
             │                                   model.cmfinder.cmsearch.tbl)
           collection(ci) ────────► COLLECT/ci/ (final partitions, RESULTS/)
      ├─ r2r (final round) ───────► r2r/cluster_<idx>.svg
      └─ network (final round) ───► network/network.graphml

Rounds: round ``ci > 1`` feeds the previous round's ``final_partition.soft``
and ``fast_cluster`` into :func:`candidate_clusters`, and the previous round's
``final_used_cmsearch`` / ``final_partition.soft`` / ``combined_cm_out`` into
:func:`run_collection` (exactly the ``iteration_num`` conditional wiring of
the ``_2r`` workflow).  The loop stops early when a round starts no new
clusters (NSPDK's own ``started=False`` stop condition) or finds no candidate
clusters at all.

R2R consensus diagrams (the new feature): after the final round's collection,
each final cluster is diagrammed with r2r.  A final cluster may merge several
candidate clusters; the **source CM** is the candidate contributing the most
partition hits to that final cluster (ties: lowest ``round.index`` key).
Members are the complete final-cluster FASTA
(``<idx>.cluster.all.fa``, including cmsearch-recruited sequences), aligned to
the source CM with ``cmalign`` and rendered by the r2r stage.

Resume: every stage keeps its own resume marker; ``force=True`` propagates to
all of them and redoes everything.
"""

from __future__ import annotations

import bz2
import dataclasses
import os
import shutil
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from .stages.cmfinder import run_cmfinder
from .stages.collect import CollectParams, CollectResult, run_collection
from .stages.gspan import GSpanParams, run_gspan_fold
from .stages.gspan_rnashapes import RnaShapesGSpanParams, run_gspan_rnashapes
from .stages.infernal import InfernalParams, run_infernal
from .stages.locarna import run_locarna_best_subtree
from .stages.network import NetworkResult, run_network_stage
from .stages.nspdk import (
    NspdkParams,
    candidate_clusters,
    read_partition,
    sparse_vect,
)
from .stages.premlocarna import run_pre_mlocarna
from .stages.preprocess import PreprocessParams, PreprocessResult, run_preprocess
from .stages.r2r import R2RClusterSpec, R2RParams, R2RStageResult, run_r2r_stage
from .stages.rnafold import RNAfoldParams, run_rnafold
from .stages.summary import run_summary_stage
from .stages.captions import run_caption_stage
from .utils import ensure_dir, log

__all__ = [
    "PipelineParams",
    "RoundResult",
    "PipelineResult",
    "run_pipeline",
    "build_r2r_specs",
]

_FLAVORS = ("rnafold", "rnashapes")


def _num_key(key: str) -> tuple[int, ...]:
    """Numeric sort key for dotted index keys (``R.I`` or a cluster index)."""
    try:
        return tuple(int(x) for x in key.split("."))
    except ValueError:  # pragma: no cover - defensive
        return (9999,)


@dataclass
class PipelineParams:
    """Pipeline-level parameters (stage parameters nest inside).

    Defaults are the shipped GraphClust-2 workflows' values: preprocessing
    ``max_length=250 / win_shift=70`` (the 1r/2r/3r workflow tool_state — the
    bare stage defaults 10000/100 are the general case), cmfinder gap value
    ``1.0`` (``--g 1.0``; MotifFinder uses ``0.9``), and the stage dataclass
    defaults otherwise.
    """

    rounds: int = 1
    flavor: str = "rnafold"  # rnafold (MFE) | rnashapes (shape suboptimals)
    force: bool = False
    r2r: bool = True  # produce per-final-cluster r2r consensus diagrams
    network: bool = True  # produce the RNA/cluster relatedness network
    summary: bool = True  # one-page A4 sheet combining all cluster diagrams
    captions: bool = True  # stats captions next to each cluster title
    jobs: int = 1  # intra-stage parallelism: LocARNA subtree alignments,
                   # cmcalibrate cpu count, RNAshapes calls (rnashapes
                   # flavor), RNAfold threads, r2r is NOT covered here
    cluster_jobs: int = 1  # candidate clusters refined concurrently
                           # (LocARNA -> cmfinder -> Infernal) + r2r diagrams
    knn: int = 10  # neighbours per candidate cluster (NSPDK + preMlocarna)
    cmfinder_gap_value: str = "1.0"  # cmfinder --g value

    preprocess: PreprocessParams = field(
        default_factory=lambda: PreprocessParams(max_length=250, win_shift=70)
    )
    rnafold: RNAfoldParams = field(default_factory=RNAfoldParams)
    gspan: GSpanParams = field(default_factory=GSpanParams)
    rnashapes_gspan: RnaShapesGSpanParams = field(
        default_factory=RnaShapesGSpanParams
    )
    nspdk: NspdkParams = field(default_factory=NspdkParams)
    collect: CollectParams = field(default_factory=CollectParams)
    infernal: InfernalParams = field(default_factory=InfernalParams)
    r2r_params: R2RParams = field(default_factory=R2RParams)

    # LocARNA option overrides (the workflow's gclust block); empty = the
    # stage defaults, which already are that gclust parameter set.
    locarna_opts: dict = field(default_factory=dict)


@dataclass
class RoundResult:
    """One clustering round's outcome."""

    ci: int
    num_candidates: int = 0
    n_models: int = 0  # candidate clusters that reached cmsearch
    skipped_clusters: list[str] = field(default_factory=list)
    fast_cluster: Path | None = None
    cluster_dir: Path | None = None
    collection: CollectResult | None = None
    # (candidate key "R.I", cm path, tblout path) per built model
    models: list[tuple[str, Path, Path]] = field(default_factory=list)
    stop: str = ""  # non-empty => the round loop halts here


@dataclass
class PipelineResult:
    """Aggregate outcome of :func:`run_pipeline`."""

    outdir: Path
    input_fasta: Path
    preproc: PreprocessResult
    svector: Path | None = None
    rounds: list[RoundResult] = field(default_factory=list)
    final_collection: CollectResult | None = None
    r2r: R2RStageResult | None = None
    network: NetworkResult | None = None
    summary: Path | None = None
    n_final_clusters: int = 0
    stop_reason: str = ""


# ---------------------------------------------------------------------------
# gSpan group merging + R2R spec construction
# ---------------------------------------------------------------------------


def _is_bz2(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(3) == b"BZh"


def _merge_gspan_files(paths: Sequence[Path], out: Path) -> Path:
    """Concatenate the group gspan files into one (decompressed) file.

    The GSPAN stage writes bz2-compressed ``{group_idx}.group.gspan`` files
    (compressed content, uncompressed name — matching the perl script).
    ``sparseVect`` consumes a single gspan dataset; with the workflow's
    ``group=10000`` every reference dataset yields exactly one group file,
    but larger inputs produce several — decompress and concatenate them in
    numeric filename order (the order the workflow's multi-input wrapper
    uses).  Compression is detected by magic bytes, not filename.
    """
    ensure_dir(out.parent)
    with open(out, "wb") as fout:
        for p in sorted(paths, key=lambda p: _num_key(p.name.split(".")[0])):
            if _is_bz2(p):
                with bz2.open(p, "rb") as fin:
                    shutil.copyfileobj(fin, fout)
            else:
                with open(p, "rb") as fin:
                    shutil.copyfileobj(fin, fout)
    return out


def build_r2r_specs(
    collection: CollectResult,
    cm_paths: dict[str, Path],
) -> list[R2RClusterSpec]:
    """Map final clusters to (source CM, complete member FASTA) for r2r.

    Reads the collection's ``final_partition.hard.merged`` (column 3 = the
    surviving candidate key ``R.I`` per hit, column 5 = final cluster index)
    and picks, per final cluster, the candidate contributing the most hits
    (ties: lowest ``R.I`` key).  Clusters whose source candidate has no CM
    (e.g. its model was never built) or that lack a member FASTA are skipped
    with a warning.
    """
    part_file = collection.final_hard_merged
    if not part_file.exists():
        return []
    tally: dict[str, Counter] = {}
    for row in read_partition(part_file):
        if len(row) < 6:
            continue
        cand, clus = row[3], row[5]
        if cand and clus:
            tally.setdefault(clus, Counter())[cand] += 1

    specs: list[R2RClusterSpec] = []
    for clus in sorted(tally, key=_num_key):
        cand = sorted(tally[clus], key=lambda k: (-tally[clus][k], _num_key(k)))[0]
        cm = cm_paths.get(cand)
        member_fa = collection.cluster_all_fa.get(clus)
        if member_fa is None or not member_fa.exists():
            # resumed collections carry an empty cluster_all_fa dict — the
            # member FASTA is on disk under RESULTS/ regardless
            candidate_fa = collection.results_dir / f"{clus}.cluster.all.fa"
            if candidate_fa.exists():
                member_fa = candidate_fa
        if cm is None or not cm.exists():
            log.warning(
                "r2r: final cluster %s — source CM for candidate %s missing "
                "(%s); skipping diagram", clus, cand, cm)
            continue
        if member_fa is None or not member_fa.exists():
            log.warning(
                "r2r: final cluster %s — member FASTA missing; skipping "
                "diagram", clus)
            continue
        specs.append(
            R2RClusterSpec(cm=cm, member_fasta=member_fa, name=f"cluster_{clus}")
        )
    return specs


# ---------------------------------------------------------------------------
# main entry point
# ---------------------------------------------------------------------------


def run_pipeline(
    input_fasta: str | Path,
    outdir: str | Path,
    params: PipelineParams | None = None,
    **overrides,
) -> PipelineResult:
    """Run the full GraphClust-2 pipeline on ``input_fasta`` into ``outdir``.

    Keyword ``overrides`` are applied to ``params`` (e.g. ``rounds=2``,
    ``flavor="rnashapes"``, ``force=True``); an explicitly passed ``params``
    object may itself be overridden.  Returns a :class:`PipelineResult` with
    every stage's outputs.
    """
    params = params or PipelineParams()
    for k, v in overrides.items():
        if not hasattr(params, k):
            raise TypeError(f"unknown pipeline parameter '{k}'")
        setattr(params, k, v)

    if params.flavor not in _FLAVORS:
        raise ValueError(
            f"flavor must be one of {_FLAVORS}, got '{params.flavor}'")
    if params.rounds < 1:
        raise ValueError(f"rounds must be >= 1, got {params.rounds}")
    if params.jobs < 1:
        raise ValueError(f"jobs must be >= 1, got {params.jobs}")
    if params.cluster_jobs < 1:
        raise ValueError(
            f"cluster_jobs must be >= 1, got {params.cluster_jobs}")

    # total thread pressure of the parallel stages: cluster_jobs candidate
    # clusters refined concurrently, each running up to jobs intra-stage
    # tasks (LocARNA subtrees / cmcalibrate / RNAshapes / RNAfold).
    n_cpu = os.cpu_count() or 1
    if params.cluster_jobs * params.jobs > n_cpu:
        log.warning(
            "cluster_jobs * jobs = %d exceeds the %d available CPU(s) — "
            "expecting oversubscription (threads will time-share)",
            params.cluster_jobs * params.jobs, n_cpu,
        )

    input_fasta = Path(input_fasta)
    if not input_fasta.exists():
        raise FileNotFoundError(f"input FASTA not found: {input_fasta}")
    outdir = ensure_dir(Path(outdir))
    force = params.force

    # ---- stage 0: preprocessing ------------------------------------------
    preproc = run_preprocess(input_fasta, outdir / "PREPROC", params.preprocess)
    data_fasta = preproc.outdir / "data.fasta"
    data_names = preproc.outdir / "data.names"
    data_map = preproc.outdir / "data.map"
    data_fasta_scan = preproc.outdir / "data.fasta.scan"
    result = PipelineResult(
        outdir=outdir, input_fasta=input_fasta, preproc=preproc
    )

    # ---- stage 1: structure encoding -> gSpan ----------------------------
    gspan_dir = ensure_dir(outdir / "GSPAN")
    if params.flavor == "rnafold":
        rnafold_params = params.rnafold
        if params.jobs > 1:
            rnafold_params = dataclasses.replace(
                rnafold_params, threads=params.jobs
            )
        fold_file = run_rnafold(
            data_fasta, gspan_dir / "data.fasta.fold", rnafold_params,
            force=force,
        )
        gspan_files = run_gspan_fold(
            fold_file, gspan_dir, params.gspan, force=force
        )
    else:
        gspan_files = run_gspan_rnashapes(
            data_fasta, gspan_dir, params.rnashapes_gspan, force=force,
            jobs=params.jobs,
        )
    if not gspan_files:
        raise RuntimeError(
            f"no gSpan files produced for {input_fasta} "
            f"(flavor={params.flavor})")

    # ---- stage 2: sparse feature vectors ----------------------------------
    svector_dir = ensure_dir(outdir / "SVECTOR")
    gspan_input = _merge_gspan_files(gspan_files, svector_dir / "group.gspan")
    svector = sparse_vect(
        gspan_input,
        svector_dir / "data.svector",
        params.nspdk,
        svector_dir / "work",
        data_fasta=data_fasta,
        force=force,
    )
    result.svector = svector

    # ---- stages 3-5: rounds -----------------------------------------------
    cm_paths: dict[str, Path] = {}  # candidate key "R.I" -> calibrated CM
    prev_fast_cluster: Path | None = None
    prev_final_soft: Path | None = None
    prev_used_cmsearch: Path | None = None
    prev_combined_cm: Path | None = None
    final_coll: CollectResult | None = None

    for ci in range(1, params.rounds + 1):
        round_res = _run_round(
            ci, params, outdir, preproc, svector, data_fasta, data_names,
            data_map, data_fasta_scan, cm_paths,
            prev_fast_cluster, prev_final_soft, prev_used_cmsearch,
            prev_combined_cm,
        )
        result.rounds.append(round_res)
        prev_fast_cluster = round_res.fast_cluster or prev_fast_cluster
        if round_res.collection is not None:
            final_coll = round_res.collection
            prev_final_soft = round_res.collection.final_soft
            prev_used_cmsearch = round_res.collection.final_used_cmsearch
            prev_combined_cm = round_res.collection.combined_cm_out
        if round_res.stop:
            result.stop_reason = round_res.stop
            break

    result.final_collection = final_coll

    # ---- stage 6: r2r consensus diagrams (final clusters) -----------------
    if params.r2r and final_coll is not None and final_coll.n_clusters > 0:
        specs = build_r2r_specs(final_coll, cm_paths)
        if specs:
            r2r_out = ensure_dir(outdir / "r2r")
            result.r2r = run_r2r_stage(
                specs, r2r_out, params.r2r_params, force=force,
                jobs=params.cluster_jobs,
            )
            result.n_final_clusters = final_coll.n_clusters
        else:
            log.warning("r2r: no final cluster could be mapped to a source "
                        "CM — no diagrams written")
    elif params.r2r:
        log.info("r2r: no final clusters — skipping diagrams")

    # ---- stage 6b: per-cluster stats captions (next to each title) --------
    if params.captions and result.r2r is not None:
        stats_file = (final_coll.results_dir / "cluster.final.stats"
                      if final_coll is not None else None)
        if stats_file is not None and stats_file.exists():
            run_caption_stage(
                result.r2r.results, stats_file,
                outdir / "GSPAN" / "data.fasta.fold",
                results_dir=final_coll.results_dir,
            )
        else:
            log.info("captions: no %s — skipping stats captions",
                     "cluster.final.stats")

    # ---- stage 7: relatedness network (final clusters) --------------------
    if params.network:
        if final_coll is not None and final_coll.n_clusters > 0:
            r2r_diagrams = None
            if result.r2r is not None:
                r2r_diagrams = {
                    r.name.removeprefix("cluster_"): r.diagram
                    for r in result.r2r.results
                    if r.ok and r.diagram is not None
                }
            result.network = run_network_stage(
                final_coll, preproc.fragments, outdir / "network",
                r2r_diagrams=r2r_diagrams, force=force,
            )
        else:
            log.info("network: no final clusters — skipping diagram")

    # ---- stage 8: one-page A4 summary of all cluster diagrams -------------
    if params.summary:
        diagrams = []
        if result.r2r is not None:
            diagrams = [(r.name, r.diagram) for r in result.r2r.results
                        if r.ok and r.diagram is not None]
        if diagrams:
            result.summary = run_summary_stage(
                diagrams, outdir / "summary", params.r2r_params,
                title=f"{Path(input_fasta).stem} — {len(diagrams)} final "
                      f"cluster(s)",
                force=force,
            )
        else:
            log.info("summary: no r2r diagrams — skipping summary sheet")

    log.info(
        "pipeline done: %d round(s), %s",
        len(result.rounds),
        f"{final_coll.n_clusters} final cluster(s)"
        if final_coll is not None else "no final clusters",
    )
    return result


def _run_round(
    ci: int,
    params: PipelineParams,
    outdir: Path,
    preproc: PreprocessResult,
    svector: Path,
    data_fasta: Path,
    data_names: Path,
    data_map: Path,
    data_fasta_scan: Path,
    cm_paths: dict[str, Path],
    prev_fast_cluster: Path | None,
    prev_final_soft: Path | None,
    prev_used_cmsearch: Path | None,
    prev_combined_cm: Path | None,
) -> RoundResult:
    """One clustering round: candidateClusters → per-cluster refinement →
    collection.  Mutates ``cm_paths`` with this round's models."""
    force = params.force
    res = RoundResult(ci=ci)

    # ---- candidate clusters ------------------------------------------------
    cand = candidate_clusters(
        data_fasta,
        data_names,
        svector,
        params.nspdk,
        ensure_dir(outdir / "NSPDK" / str(ci)),
        ci=ci,
        final_partition_soft=prev_final_soft,
        fast_cluster_last_round=prev_fast_cluster,
        force=force,
    )
    res.num_candidates = cand.num_candidates
    res.fast_cluster = cand.fast_cluster
    log.info("Round %d: %d candidate clusters (started=%s)",
             ci, cand.num_candidates, cand.started)
    if not cand.started:
        res.stop = cand.stop_reason
        return res
    if cand.fast_cluster is None or cand.num_candidates == 0:
        res.stop = "no candidate clusters found"
        return res

    # ---- pre-MoLocarna: per-cluster subsets / trees -----------------------
    cluster_dir = run_pre_mlocarna(
        cand.fast_cluster,
        data_fasta,
        cand.fast_cluster_sim,
        data_map,
        params.knn,
        ci=ci,
        cluster_dir=outdir / "CLUSTER",
        force=force,
    )
    res.cluster_dir = cluster_dir
    with open(cand.fast_cluster) as fh:
        n_clusters = sum(1 for line in fh if line.strip())

    # ---- per-candidate-cluster refinement ---------------------------------
    def _refine_cluster(i: int) -> tuple[str, object, Path]:
        """LocARNA -> cmfinder -> Infernal for candidate cluster ``ci.i``.

        Returns ``(clus, infernal_result_or_None, model_tree_fa)``; the
        Infernal result is None when LocARNA found no passing subtree.  Each
        cluster writes only its own LOCARNA/CMFINDER/INFERNAL directories,
        so clusters are independent and can be refined concurrently.
        """
        clus = f"{ci}.{i}"
        center_fa = cluster_dir / f"{clus}.center.fa"
        tree_file = cluster_dir / f"{clus}.tree"
        matrix_tree = cluster_dir / f"{clus}.matrix.tree"
        cmfinder_fa = cluster_dir / f"{clus}.cmfinder.fa"
        model_tree = cluster_dir / f"{clus}.model.tree.fa"

        locarna_wd = ensure_dir(outdir / "LOCARNA" / clus)
        best_aln = run_locarna_best_subtree(
            center_fa, tree_file, matrix_tree, data_map, locarna_wd,
            jobs=params.jobs, force=force, **params.locarna_opts,
        )
        if best_aln is None:
            return clus, None, model_tree

        stk = run_cmfinder(
            best_aln, cmfinder_fa,
            ensure_dir(outdir / "CMFINDER" / clus),
            gap_flag="--g",
            gap_value=params.cmfinder_gap_value,
            force=force,
        )
        # --jobs only speeds things up (seeded calibration is thread-count
        # invariant — see InfernalParams); the workflow passes no --cpu.
        infernal_params = params.infernal
        if params.jobs > 1 and infernal_params.calibrate_cpu is None:
            infernal_params = dataclasses.replace(
                infernal_params, calibrate_cpu=params.jobs
            )
        infer = run_infernal(
            stk, data_fasta_scan,
            ensure_dir(outdir / "INFERNAL" / clus),
            infernal_params,
            force=force,
        )
        return clus, infer, model_tree

    indices = list(range(1, n_clusters + 1))
    if params.cluster_jobs > 1 and n_clusters > 1:
        log.info(
            "Round %d: refining %d candidate clusters with %d parallel "
            "worker(s) — note that each concurrent cmsearch holds the scan "
            "database in memory", ci, n_clusters, params.cluster_jobs,
        )
        with ThreadPoolExecutor(max_workers=params.cluster_jobs) as pool:
            outcomes = list(pool.map(_refine_cluster, indices))
    else:
        outcomes = [_refine_cluster(i) for i in indices]

    tblouts: list[tuple[int, int, Path]] = []
    model_tree_fa: list[tuple[int, int, Path]] = []
    for idx, (clus, infer, model_tree) in zip(indices, outcomes):
        model_tree_fa.append((ci, idx, model_tree))
        if infer is None:
            log.warning("cluster %s: LocARNA found no passing subtree — "
                        "no model built", clus)
            res.skipped_clusters.append(clus)
            continue
        cm_paths[clus] = infer.cm
        tblouts.append((ci, idx, infer.tblout))
        res.models.append((clus, infer.cm, infer.tblout))
    res.n_models = len(res.models)
    log.info("Round %d: %d/%d candidate clusters reached cmsearch",
             ci, res.n_models, n_clusters)

    # ---- collection ---------------------------------------------------------
    if not tblouts:
        log.warning("Round %d: no models built — skipping collection", ci)
        return res
    coll = run_collection(
        fasta_dir=preproc.outdir,
        cmsearch_tblouts=tblouts,
        model_tree_fa=model_tree_fa,
        params=params.collect,
        ci=ci,
        prev_final_soft=prev_final_soft,
        prev_used_cmsearch=prev_used_cmsearch,
        prev_combined_cm=prev_combined_cm,
        outdir=ensure_dir(outdir / "COLLECT" / str(ci)),
        force=force,
    )
    res.collection = coll
    return res