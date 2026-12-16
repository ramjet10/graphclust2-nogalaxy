"""Tests for the end-to-end pipeline orchestrator and the CLI.

Unit tier (no external binaries): gSpan group merging, the final-cluster →
source-CM mapping for the r2r stage, the parallel per-candidate refinement
(``cluster_jobs``), and parameter validation.  Integration tier (requires the
full toolchain: RNAfold, NSPDK, LocARNA, cmfinder, Infernal, r2r): a full
pipeline run on the 16 RF00005 sequences of the CMFinder test-data alignment.
"""

from __future__ import annotations

import bz2
import shutil
import threading
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import networkx as nx
import pytest

from graphclust2.formats.stockholm import parse_stockholm
from graphclust2.pipeline import (
    PipelineParams,
    PipelineResult,
    _merge_gspan_files,
    _num_key,
    build_r2r_specs,
    run_pipeline,
)
from graphclust2.stages.collect import CollectResult

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "CMFinder"
    / "test-data"
)
STK = TESTDATA / "model.cmfinder.stk"

_TOOLS = ("RNAfold", "NSPDK", "locarna", "cmfinder", "RNAalifold",
          "cmbuild", "cmcalibrate", "cmsearch", "cmalign", "r2r")
HAS_ALL_TOOLS = all(shutil.which(b) is not None for b in _TOOLS)
requires_all_tools = pytest.mark.skipif(
    not HAS_ALL_TOOLS, reason="full toolchain not available"
)


# ---------------------------------------------------------------------------
# unit tier — helpers
# ---------------------------------------------------------------------------


def test_num_key():
    assert _num_key("1") == (1,)
    assert _num_key("2.10") == (2, 10)
    assert _num_key("10.2") > _num_key("9.99")
    assert _num_key("abc") == (9999,)


def test_merge_gspan_files_single_and_multiple(tmp_path):
    # one bz2-compressed group file (the common case)
    a = tmp_path / "1.group.gspan"
    with bz2.open(a, "wt") as fh:
        fh.write("graph one\n")
    out = _merge_gspan_files([a], tmp_path / "group.gspan")
    assert out.read_text() == "graph one\n"

    # several groups (bz2 and plain, unsorted filenames) merge in numeric
    # order and are all decompressed
    b = tmp_path / "10.group.gspan"
    b.write_text("graph ten\n")
    c = tmp_path / "2.group.gspan"
    with bz2.open(c, "wt") as fh:
        fh.write("graph two\n")
    out2 = _merge_gspan_files([b, c, a], tmp_path / "sub" / "group.gspan")
    assert out2.read_text() == "graph one\ngraph two\ngraph ten\n"


# ---------------------------------------------------------------------------
# unit tier — build_r2r_specs (final cluster -> source CM mapping)
# ---------------------------------------------------------------------------


def _make_collect(tmp_path: Path, partition_lines: list[str],
                  cluster_fa: dict[str, str] | None = None) -> CollectResult:
    """A CollectResult stand-in with a real partition file on disk."""
    outdir = tmp_path / "COLLECT"
    results_dir = outdir / "RESULTS"
    part_file = results_dir / "partitions" / "final_partition.hard.merged"
    part_file.parent.mkdir(parents=True, exist_ok=True)
    part_file.write_text("".join(line + "\n" for line in partition_lines))
    cluster_all_fa: dict[str, Path] = {}
    for clus, fa_body in (cluster_fa or {}).items():
        fa = results_dir / f"{clus}.cluster.all.fa"
        fa.write_text(fa_body)
        cluster_all_fa[clus] = fa
    return CollectResult(
        outdir=outdir,
        results_dir=results_dir,
        final_stats=results_dir / "cluster.final.stats",
        full_tab=results_dir / "fullTab.tabular",
        final_soft=results_dir / "partitions" / "final_partition.soft",
        final_hard_best=results_dir / "partitions" / "final_partition.hard.best",
        final_hard_merged=part_file,
        final_used_cmsearch=results_dir / "partitions"
        / "final_partition.used_cmsearch",
        final_overlap_matrix=results_dir / "partitions"
        / "final_overlap.matrix",
        final_overlap_map=results_dir / "partitions" / "final_overlap.map",
        combined_cm_out=outdir / "combined_cm_out",
        evaluation=results_dir / "evaluation.txt",
        results_zip=outdir / "RESULTS.zip",
        cluster_all_fa=cluster_all_fa,
    )


def _line(key: str, bitscore: str, cand: str, clus: str) -> str:
    """Partition row: key bitscore evalue <surviving-cand> <cand> <final-idx>."""
    return f"{key} {bitscore} 0.001 {cand} {cand} {clus}"


def test_r2r_specs_picks_dominant_candidate(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            # final cluster 1: candidate 1.1 dominates (3 vs 1)
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            _line("SEQ3#1#20#+", "26.0", "1.1", "1"),
            _line("SEQ4#1#20#+", "24.0", "1.2", "1"),
            # final cluster 2: single candidate 2.1
            _line("SEQ5#1#20#+", "22.0", "2.1", "2"),
            _line("SEQ6#1#20#+", "21.0", "2.1", "2"),
        ],
        cluster_fa={"1": ">a\nACGU\n", "2": ">b\nACGU\n"},
    )
    cm_paths = {
        "1.1": tmp_path / "cm11.cm",
        "1.2": tmp_path / "cm12.cm",
        "2.1": tmp_path / "cm21.cm",
    }
    for p in cm_paths.values():
        p.write_text("CM\n")

    specs = build_r2r_specs(coll, cm_paths)
    assert [s.name for s in specs] == ["cluster_1", "cluster_2"]
    assert specs[0].cm == cm_paths["1.1"]  # dominant, not the merged-in one
    assert specs[1].cm == cm_paths["2.1"]
    assert specs[0].member_fasta.name == "1.cluster.all.fa"


def test_r2r_specs_tie_breaks_on_lowest_key(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.2", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
        ],
        cluster_fa={"1": ">a\nACGU\n"},
    )
    cm_paths = {"1.1": tmp_path / "cm11.cm", "1.2": tmp_path / "cm12.cm"}
    for p in cm_paths.values():
        p.write_text("CM\n")
    specs = build_r2r_specs(coll, cm_paths)
    assert len(specs) == 1
    assert specs[0].cm == cm_paths["1.1"]  # tie -> lowest R.I key


def test_r2r_specs_skips_missing_cm(tmp_path):
    coll = _make_collect(
        tmp_path,
        [_line("SEQ1#1#20#+", "30.0", "9.9", "1")],
        cluster_fa={"1": ">a\nACGU\n"},
    )
    specs = build_r2r_specs(coll, {"1.1": tmp_path / "cm11.cm"})
    assert specs == []  # candidate 9.9 has no CM


def test_r2r_specs_member_fasta_fallback_to_disk(tmp_path):
    """Resumed collections carry an empty cluster_all_fa — the member FASTA
    is still on disk under RESULTS/."""
    coll = _make_collect(
        tmp_path,
        [_line("SEQ1#1#20#+", "30.0", "1.1", "1")],
        cluster_fa=None,  # dict stays empty, but write the file manually
    )
    fa = coll.results_dir / "1.cluster.all.fa"
    fa.write_text(">a\nACGU\n")
    cm = tmp_path / "cm11.cm"
    cm.write_text("CM\n")
    specs = build_r2r_specs(coll, {"1.1": cm})
    assert len(specs) == 1
    assert specs[0].member_fasta == fa


def test_r2r_specs_no_partition_file(tmp_path):
    coll = _make_collect(tmp_path, [])
    coll.final_hard_merged.unlink()
    assert build_r2r_specs(coll, {}) == []


# ---------------------------------------------------------------------------
# unit tier — parameter validation
# ---------------------------------------------------------------------------


def test_pipeline_validation(tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text(">a\nACGU\n")
    out = tmp_path / "out"

    with pytest.raises(ValueError, match="flavor"):
        run_pipeline(fa, out, flavor="bogus")
    with pytest.raises(ValueError, match="rounds"):
        run_pipeline(fa, out, rounds=0)
    with pytest.raises(TypeError, match="unknown pipeline parameter"):
        run_pipeline(fa, out, nonsense=1)
    with pytest.raises(FileNotFoundError):
        run_pipeline(tmp_path / "missing.fa", out)
    with pytest.raises(ValueError, match=r"^jobs must"):
        run_pipeline(fa, out, jobs=0)
    with pytest.raises(ValueError, match=r"cluster_jobs must"):
        run_pipeline(fa, out, cluster_jobs=0)


def test_pipeline_params_defaults():
    p = PipelineParams()
    assert p.flavor == "rnafold"
    assert p.rounds == 1
    assert p.r2r is True
    assert p.network is True  # relatedness network on by default
    assert p.jobs == 1
    assert p.cluster_jobs == 1  # serial refinement by default
    assert p.preprocess.max_length == 250  # workflow value, not 10000
    assert p.preprocess.win_shift == 70
    assert p.cmfinder_gap_value == "1.0"
    assert p.knn == 10


# ---------------------------------------------------------------------------
# unit tier — parallel per-candidate refinement (_run_round)
# ---------------------------------------------------------------------------


def _install_round_mocks(monkeypatch, tmp_path, sleeps, n_cand):
    """Replace every external stage inside ``_run_round`` with a recorder.

    ``sleeps`` maps candidate keys (``"1.1"`` ...) to the seconds the fake
    LocARNA call for that candidate sleeps — chosen so completion order is
    the *reverse* of submission order.  Candidate ``"1.2"`` always returns
    no passing subtree (the skip path).  Returns a state dict with the
    observed ``max_active`` refinement count and the fake collection's
    kwargs.
    """
    import graphclust2.pipeline as pl
    from graphclust2.stages.nspdk import CandidateClustersResult

    fast_cluster = tmp_path / "fast_cluster"
    fast_cluster.write_text(
        "".join(f"c{i}\n" for i in range(1, n_cand + 1)))

    state = {"max_active": 0, "collected": None}
    lock = threading.Lock()
    active = 0

    def fake_candidate_clusters(*args, **kwargs):
        return CandidateClustersResult(
            ci=1, workdir=tmp_path, fast_cluster=fast_cluster,
            fast_cluster_sim=fast_cluster, num_candidates=n_cand,
        )

    def fake_pre_mlocarna(fast_cluster, data_fasta, sim, data_map, knn,
                          *, ci=1, cluster_dir=None, force=False):
        cd = Path(cluster_dir)
        cd.mkdir(parents=True, exist_ok=True)
        return cd

    def fake_locarna(center_fa, tree_file, matrix_tree, data_map, wd,
                     *, jobs=1, force=False, **opts):
        nonlocal active
        clus = Path(center_fa).name[: -len(".center.fa")]
        with lock:
            active += 1
            state["max_active"] = max(state["max_active"], active)
        try:
            time.sleep(sleeps[clus])
            if clus == "1.2":
                return None  # LocARNA found no passing subtree -> skip
            return Path(wd) / "best.stk"
        finally:
            with lock:
                active -= 1

    def fake_cmfinder(best_aln, cmfinder_fa, wd, **kwargs):
        return Path(cmfinder_fa)

    def fake_infernal(stk, scan_fa, wd, infernal_params, *, force=False):
        wd = Path(wd)
        wd.mkdir(parents=True, exist_ok=True)
        cm, tbl = wd / "model.cm", wd / "model.tblout"
        cm.write_text("CM\n")
        tbl.write_text("# tblout\n")
        return SimpleNamespace(cm=cm, tblout=tbl)

    def fake_collection(**kwargs):
        state["collected"] = kwargs
        return SimpleNamespace(
            final_soft=tmp_path / "soft",
            final_used_cmsearch=tmp_path / "used",
            combined_cm_out=tmp_path / "cmout",
        )

    monkeypatch.setattr(pl, "candidate_clusters", fake_candidate_clusters)
    monkeypatch.setattr(pl, "run_pre_mlocarna", fake_pre_mlocarna)
    monkeypatch.setattr(pl, "run_locarna_best_subtree", fake_locarna)
    monkeypatch.setattr(pl, "run_cmfinder", fake_cmfinder)
    monkeypatch.setattr(pl, "run_infernal", fake_infernal)
    monkeypatch.setattr(pl, "run_collection", fake_collection)
    return state


def _call_round(tmp_path, params):
    import graphclust2.pipeline as pl

    cm_paths: dict[str, Path] = {}
    res = pl._run_round(
        1, params, tmp_path, SimpleNamespace(outdir=tmp_path),
        tmp_path / "svector", tmp_path / "data.fasta", tmp_path / "names",
        tmp_path / "map", tmp_path / "scan.fasta", cm_paths,
        None, None, None, None,
    )
    return res, cm_paths


def test_run_round_parallel_refinement_order_and_concurrency(
        tmp_path, monkeypatch):
    """cluster_jobs > 1: results are collected in submission order despite
    the reversed completion order, skips are recorded, and the candidates
    really ran concurrently."""
    state = _install_round_mocks(
        monkeypatch, tmp_path,
        sleeps={"1.1": 0.05, "1.2": 0.0, "1.3": 0.05}, n_cand=3,
    )
    res, cm_paths = _call_round(tmp_path, PipelineParams(cluster_jobs=2))

    # pool.map preserves submission order (1.1 before 1.3 even though 1.3
    # finishes first); 1.2 skipped via the no-subtree path
    assert [m[0] for m in res.models] == ["1.1", "1.3"]
    assert res.skipped_clusters == ["1.2"]
    assert res.n_models == 2
    assert set(cm_paths) == {"1.1", "1.3"}

    collected = state["collected"]
    assert [(c, i) for c, i, _ in collected["cmsearch_tblouts"]] == \
        [(1, 1), (1, 3)]
    # model trees are passed for every candidate, skipped ones included
    assert [(c, i) for c, i, _ in collected["model_tree_fa"]] == \
        [(1, 1), (1, 2), (1, 3)]

    # 2 workers with overlapping sleeps -> genuine concurrency
    assert state["max_active"] >= 2


def test_run_round_serial_refinement_never_overlaps(tmp_path, monkeypatch):
    """cluster_jobs = 1 (default): strictly serial, same order/results."""
    state = _install_round_mocks(
        monkeypatch, tmp_path,
        sleeps={"1.1": 0.02, "1.2": 0.0, "1.3": 0.02}, n_cand=3,
    )
    res, _ = _call_round(tmp_path, PipelineParams(cluster_jobs=1))
    assert [m[0] for m in res.models] == ["1.1", "1.3"]
    assert res.skipped_clusters == ["1.2"]
    assert state["max_active"] == 1


def test_run_round_single_candidate_stays_serial(tmp_path, monkeypatch):
    """One candidate -> serial path even when cluster_jobs > 1."""
    state = _install_round_mocks(
        monkeypatch, tmp_path, sleeps={"1.1": 0.0}, n_cand=1,
    )
    res, _ = _call_round(tmp_path, PipelineParams(cluster_jobs=4))
    assert [m[0] for m in res.models] == ["1.1"]
    assert state["max_active"] == 1


# ---------------------------------------------------------------------------
# integration tier — full pipeline on the 16 RF00005 sequences
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def rf00005_fasta(tmp_path_factory) -> Path:
    """The 16 RF00005 positives of the CMFinder test-data, ungapped."""
    fa = tmp_path_factory.mktemp("rf00005") / "rf00005.fa"
    recs = parse_stockholm(STK)
    seqs = next(iter(recs.values())).features
    with open(fa, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n{seq.replace('-', '').replace('.', '')}\n")
    return fa


@requires_all_tools
def test_pipeline_end_to_end(rf00005_fasta, tmp_path):
    result = run_pipeline(rf00005_fasta, tmp_path / "out")
    assert isinstance(result, PipelineResult)

    # preprocessing + feature stages ran
    assert (result.preproc.outdir / "data.fasta").exists()
    assert (result.preproc.outdir / "data.fasta.scan").exists()
    assert result.svector is not None and result.svector.exists()
    assert (tmp_path / "out" / "GSPAN" / "data.fasta.fold").exists()

    # round 1 ran; the homologous RF00005 set must yield candidates
    assert len(result.rounds) == 1
    round1 = result.rounds[0]
    assert round1.num_candidates > 0
    assert round1.fast_cluster is not None
    assert round1.cluster_dir is not None
    assert (round1.cluster_dir / "1.1.center.fa").exists()

    # every candidate that reached a model has a CM + tblout on disk
    for clus, cm, tblout in round1.models:
        assert cm.exists(), f"{clus}: missing CM"
        assert tblout.exists(), f"{clus}: missing tblout"

    # collection produced a partition; r2r diagrammed the final clusters
    assert result.final_collection is not None
    assert result.final_collection.final_hard_merged.exists()
    assert result.r2r is not None
    assert result.r2r.n_ok >= 1
    svgs = sorted((tmp_path / "out" / "r2r").glob("cluster_*.svg"))
    assert svgs, "no r2r SVG written"
    for svg in svgs:
        assert svg.stat().st_size > 1000
        # stats caption under the title (captions default on)
        assert svg.read_text().count('id="graphclust2-caption"') == 1

    # relatedness network: readable GraphML with RNA + cluster nodes, and
    # the r2r diagrams are linked in as a node attribute
    assert result.network is not None
    assert result.network.graphml.exists()
    assert (tmp_path / "out" / "network" / "network.stats.txt").exists()
    g = nx.read_graphml(result.network.graphml)
    n_rna = sum(1 for _, d in g.nodes(data=True)
                if d.get("node_type") == "rna")
    n_clus = sum(1 for _, d in g.nodes(data=True)
                 if d.get("node_type") == "cluster")
    assert n_rna == result.network.n_rna_nodes > 0
    assert n_clus == result.network.n_cluster_nodes
    assert n_clus == result.final_collection.n_clusters
    assert len(g.edges) == result.network.n_edges
    for _, d in g.nodes(data=True):
        if d.get("node_type") == "cluster" and d.get("r2r_svg"):
            assert Path(d["r2r_svg"]).exists()

    # one-page A4 summary sheet combining every diagram, single legend
    assert result.summary is not None and result.summary.exists()
    sheet = result.summary.read_text()
    assert result.summary.name == "summary.svg"
    assert sheet.count('id="graphclust2-legend"') == 1
    for svg in svgs:
        assert f'id="{svg.stem}"' in sheet  # every structure embedded
        # captions ride along inside each embedded structure, namespaced
        assert f'id="{svg.stem}-graphclust2-caption"' in sheet
    ET.fromstring(sheet)


@requires_all_tools
def test_pipeline_resume(rf00005_fasta, tmp_path):
    """A second run over a completed output dir resumes (no redo) and still
    produces the r2r diagrams (whose CM paths are rebuilt from the resume
    markers) and the relatedness network (rebuilt from the GraphML)."""
    out = tmp_path / "out"
    first = run_pipeline(rf00005_fasta, out)
    n_svgs = len(list((out / "r2r").glob("cluster_*.svg")))
    assert n_svgs >= 1

    second = run_pipeline(rf00005_fasta, out)
    assert second.final_collection is not None
    assert second.final_collection.n_clusters == first.final_collection.n_clusters
    # r2r resumed too: diagrams still present, none lost
    assert len(list((out / "r2r").glob("cluster_*.svg"))) == n_svgs
    # captions are idempotent: re-running the stage leaves exactly one each
    for svg in (out / "r2r").glob("cluster_*.svg"):
        assert svg.read_text().count('id="graphclust2-caption"') == 1
    # network stage resumed from its marker: same graph counts
    assert second.network is not None
    assert second.network.graphml.exists()
    assert second.network.n_rna_nodes == first.network.n_rna_nodes
    assert second.network.n_edges == first.network.n_edges
    # summary sheet resumed from its marker too (rebuilt on resume runs even
    # though every r2r diagram is skipped)
    assert second.summary is not None and second.summary.exists()
    assert second.summary.read_text().count(
        'id="graphclust2-legend"') == 1