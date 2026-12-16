"""Tests for the end-to-end pipeline orchestrator and the CLI.

Unit tier (no external binaries): gSpan group merging, the final-cluster →
source-CM mapping for the r2r stage, and parameter validation.  Integration
tier (requires the full toolchain: RNAfold, NSPDK, LocARNA, cmfinder,
Infernal, r2r): a full pipeline run on the 16 RF00005 sequences of the
CMFinder test-data alignment.
"""

from __future__ import annotations

import bz2
import shutil
from pathlib import Path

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


def test_pipeline_params_defaults():
    p = PipelineParams()
    assert p.flavor == "rnafold"
    assert p.rounds == 1
    assert p.r2r is True
    assert p.preprocess.max_length == 250  # workflow value, not 10000
    assert p.preprocess.win_shift == 70
    assert p.cmfinder_gap_value == "1.0"
    assert p.knn == 10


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


@requires_all_tools
def test_pipeline_resume(rf00005_fasta, tmp_path):
    """A second run over a completed output dir resumes (no redo) and still
    produces the r2r diagrams (whose CM paths are rebuilt from the resume
    markers)."""
    out = tmp_path / "out"
    first = run_pipeline(rf00005_fasta, out)
    n_svgs = len(list((out / "r2r").glob("cluster_*.svg")))
    assert n_svgs >= 1

    second = run_pipeline(rf00005_fasta, out)
    assert second.final_collection is not None
    assert second.final_collection.n_clusters == first.final_collection.n_clusters
    # r2r resumed too: diagrams still present, none lost
    assert len(list((out / "r2r").glob("cluster_*.svg"))) == n_svgs