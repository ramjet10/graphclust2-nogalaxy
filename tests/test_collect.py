"""Regression + unit tests for the cluster collection & reporting stage.

Golden regression against the GraphClust Galaxy CollectResults tool's shipped
test-data (reference/galaxytools/tools/GraphClust/CollectResults/test-data/):
one end-to-end run on the two cmsearch tblouts + model-tree FASTAs + the
preprocessed ``FASTA/`` directory, compared against the golden ``RESULTS/``
tree, ``combined_cm_out``, ``fullTab.tabular`` and ``evaluation1.txt``.

Two caveats baked into the goldens (and handled here):

* **Stale unfiltered files.**  ``RESULTS/1.cluster.part`` (47 lines) and
  ``RESULTS/1.cluster.stats`` (SEQS 47 / IDS_UNIQUE 44) come from a run
  *without* the bitscore cutoff, and disagree with the self-consistent
  filtered goldens (38-line partitions, ``1.cluster.all`` 34/4,
  ``cluster.final.stats`` 34/34 + 4/4).  These stale files are therefore not
  byte-compared; instead we assert the filtered values and that the stale
  golden is a superset of our output.
* **perl hash-order nondeterminism.**  The within-tie order of
  ``<idx>.cluster.all`` and the hash-keyed files ``<idx>.cluster.part`` /
  ``<idx>.cluster.all.fa`` come from perl ``keys %hash`` iteration.  They are
  compared as sorted line sets (the Galaxy XML test only "contains"-checks
  these).

``evaluation.txt`` numbers were computed with scikit-learn 0.18.1 (notably
``adjusted_mutual_info_score`` changed since), so we assert structure and the
stable metrics' values, not bytes.
"""

from __future__ import annotations

import filecmp
import zipfile
from pathlib import Path

import pytest

from graphclust2.stages.collect import (
    CMHit,
    CollectParams,
    run_collection,
    _do_overlap_matrix,
    _filter_clusters,
    _get_true_location,
    _make_unique_hits,
    _read_cm_tabfile,
)
from graphclust2.stages.nspdk import str2frag

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "CollectResults"
    / "test-data"
)
GOLD_RESULTS = TESTDATA / "RESULTS"

DEFAULT_TBL = [(1, 1, TESTDATA / "1.tabular"), (1, 2, TESTDATA / "2.tabular")]
DEFAULT_MT = [
    (1, 1, TESTDATA / "1.1.model.tree.fa"),
    (1, 2, TESTDATA / "1.2.model.tree.fa"),
]


def _collect(outdir, fasta_dir, tblouts=None, model_tree=None, force=False,
             **params_kw):
    """Standard end-to-end collection call with the XML-test parameters
    (``cm_bitscore_sig=0.0``), overridable via ``params_kw``."""
    params_kw.setdefault("cm_bitscore_sig", 0.0)
    return run_collection(
        fasta_dir=fasta_dir,
        cmsearch_tblouts=DEFAULT_TBL if tblouts is None else tblouts,
        model_tree_fa=DEFAULT_MT if model_tree is None else model_tree,
        params=CollectParams(**params_kw),
        outdir=outdir,
        force=force,
    )


# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def fasta_dir(tmp_path_factory):
    """The preprocessed ``FASTA/`` directory, extracted from FASTA.zip."""
    base = tmp_path_factory.mktemp("collect_fasta")
    with zipfile.ZipFile(TESTDATA / "FASTA.zip") as zf:
        zf.extractall(base)
    return base / "FASTA"


@pytest.fixture(scope="module")
def golden_run(fasta_dir, tmp_path_factory):
    """One end-to-end collection run on the golden test data (module scope)."""
    return _collect(tmp_path_factory.mktemp("collect_e2e"), fasta_dir)


@pytest.fixture(scope="module")
def golden_zip(tmp_path_factory):
    """The golden RESULTS.zip, extracted (holds fullTab.tabular)."""
    base = tmp_path_factory.mktemp("collect_zip")
    with zipfile.ZipFile(TESTDATA / "RESULTS.zip") as zf:
        zf.extractall(base)
    return base


# ---------------------------------------------------------------------------
# (a) end-to-end golden regression
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "rel",
    [
        "partitions/final_partition.soft",
        "partitions/final_partition.hard.best",
        "partitions/final_partition.hard.merged",
        "partitions/final_partition.used_cmsearch",
        "partitions/final_overlap.matrix",
        "partitions/final_overlap.map",
        "cluster.final.stats",
        "2.cluster.all",
        "1.cluster.top5.fa",
        "2.cluster.top5.fa",
        "2.cluster.stats",
    ],
)
def test_golden_byte_equal(golden_run, rel):
    got = golden_run.results_dir / rel
    assert got.exists(), f"missing output {rel}"
    assert filecmp.cmp(GOLD_RESULTS / rel, got, shallow=False), (
        f"{rel} differs from golden"
    )


def test_golden_combined_cm_out(golden_run):
    assert filecmp.cmp(TESTDATA / "combined_cm_out",
                       golden_run.combined_cm_out, shallow=False)


def test_golden_full_tab(golden_run, golden_zip):
    """fullTab.tabular lives only inside the golden RESULTS.zip."""
    assert filecmp.cmp(golden_zip / "fullTab.tabular",
                       golden_run.full_tab, shallow=False)


def test_golden_cluster_all_is_set_equal(golden_run):
    """1.cluster.all: identical line multiset, tie-order may differ (perl
    hash order)."""
    got = sorted((golden_run.results_dir / "1.cluster.all").read_text()
                 .splitlines())
    gold = sorted((GOLD_RESULTS / "1.cluster.all").read_text().splitlines())
    assert got == gold


@pytest.mark.parametrize("n", ["1", "2"])
def test_golden_cluster_part_set_or_subset(golden_run, n):
    """<n>.cluster.part: 2.cluster.part set-equal; 1.cluster.part golden is
    the stale 47-hit run, our filtered 34 hits are a subset."""
    got = (golden_run.results_dir / f"{n}.cluster.part").read_text().splitlines()
    gold = (GOLD_RESULTS / f"{n}.cluster.part").read_text().splitlines()
    if n == "2":
        assert sorted(got) == sorted(gold)
    else:
        assert len(got) == 34            # filtered run
        assert len(gold) == 47           # stale unfiltered golden
        assert set(got) <= set(gold)     # ours is a subset of the stale one


@pytest.mark.parametrize("n", ["1", "2"])
def test_golden_cluster_all_fa_set_or_subset(golden_run, n):
    """<n>.cluster.all.fa: 2 set-equal; 1 golden is stale (47 hits / 94
    lines), our filtered 34 hits (68 lines) are a subset."""
    got = (golden_run.results_dir / f"{n}.cluster.all.fa").read_text().splitlines()
    gold = (GOLD_RESULTS / f"{n}.cluster.all.fa").read_text().splitlines()
    if n == "2":
        assert sorted(got) == sorted(gold)
    else:
        assert len(got) == 68            # 34 hits * 2 lines
        assert len(gold) == 94           # 47 hits * 2 lines (stale)
        assert set(got) <= set(gold)


def test_golden_cluster_1_stats_is_filtered(golden_run):
    """1.cluster.stats: golden is the stale 47/44 run; assert the
    self-consistent filtered values (34 SEQS / 34 IDS_UNIQUE / 1 MODEL)."""
    text = (golden_run.results_dir / "1.cluster.stats").read_text()
    assert text == "CLUSTER 1 SEQS 34 IDS_UNIQUE 34 MODELS 1 \n"
    stale = (GOLD_RESULTS / "1.cluster.stats").read_text()
    assert "SEQS  47" in stale or "SEQS 47" in stale  # golden is stale


def test_golden_top5_fa_header_format(golden_run):
    """top5.fa header carries RESULT/SCORE/EVALUE/CLUSTER/LOC + the appended
    scan header (with ORIGID/ORIGHEAD)."""
    lines = (golden_run.results_dir / "1.cluster.top5.fa").read_text().splitlines()
    headers = [ln for ln in lines if ln.startswith(">")]
    assert len(headers) == 5
    for h in headers:
        assert " RESULT " in h and " SCORE " in h and " EVALUE " in h
        assert " CLUSTER 1.1 LOC " in h
        assert "ORIGID" in h and "ORIGHEAD" in h


def test_golden_evaluation_structure(golden_run):
    """evaluation.txt: 5 metric lines; stable metrics match the golden within
    float rounding, AMI is present (value drifts with sklearn version)."""
    text = (golden_run.results_dir / "evaluation.txt").read_text()
    fields = {}
    for line in text.splitlines():
        name, _, value = line.partition(":")
        fields[name.strip()] = float(value.strip())
    assert set(fields) == {
        "completeness_score", "homogeneity_score", "adjusted_rand_score",
        "adjusted_mutual_info_score", "v_measure_score",
    }
    assert fields["completeness_score"] == pytest.approx(0.533962565156, abs=1e-9)
    assert fields["homogeneity_score"] == pytest.approx(1.0, abs=1e-9)
    assert fields["adjusted_rand_score"] == pytest.approx(0.551625093777, abs=1e-9)
    assert fields["v_measure_score"] == pytest.approx(0.696187217713, abs=1e-9)
    assert 0.0 <= fields["adjusted_mutual_info_score"] <= 1.0


def test_results_zip_contains_key_entries(golden_run):
    assert golden_run.results_zip.exists()
    with zipfile.ZipFile(golden_run.results_zip) as zf:
        names = set(zf.namelist())
    for entry in [
        "cluster.final.stats",
        "fullTab.tabular",
        "evaluation.txt",
        "partitions/final_partition.soft",
        "partitions/final_partition.hard.merged",
        "1.cluster.all",
        "1.cluster.top5.fa",
        "2.cluster.all",
    ]:
        assert entry in names, f"RESULTS.zip missing {entry}"


def test_sig0_and_sig1_partition_identical(fasta_dir, tmp_path):
    """cm_bitscore_sig 0 (XML test) vs 1 (production 1r) give the same
    partition — both cut at bitscore >= cm_min_bitscore=20."""
    r0 = _collect(tmp_path / "sig0", fasta_dir, cm_bitscore_sig=0.0)
    r1 = _collect(tmp_path / "sig1", fasta_dir, cm_bitscore_sig=1.0)
    assert filecmp.cmp(r0.final_hard_merged, r1.final_hard_merged, shallow=False)
    assert filecmp.cmp(r0.final_stats, r1.final_stats, shallow=False)


def test_resume_marker_skips(fasta_dir, tmp_path):
    """A completed stage (resume marker present) is a no-op on rerun."""
    out = tmp_path / "run"
    res = _collect(out, fasta_dir)
    assert res.final_stats.exists()
    victim = res.results_dir / "1.cluster.all"
    victim.unlink()
    res2 = _collect(out, fasta_dir, force=False)
    assert not victim.exists()           # skipped, not recreated
    assert res2.final_stats.exists()
    # the no-op path still reconstructs counts from existing outputs
    assert res2.n_clusters == 2


def test_force_redoes(fasta_dir, tmp_path):
    out = tmp_path / "run"
    res = _collect(out, fasta_dir)
    victim = res.results_dir / "1.cluster.all"
    victim.unlink()
    res2 = _collect(out, fasta_dir, force=True)
    assert victim.exists()               # recreated
    assert res2.n_clusters == 2


# ---------------------------------------------------------------------------
# (b) round-2 reuse + CI round filtering
# ---------------------------------------------------------------------------


def test_round2_reuses_previous_soft_partition(fasta_dir, tmp_path):
    """Round 2: hits of an already-used cluster (1.1) are reused verbatim from
    the previous round's soft partition (part2frags), not re-parsed from a
    tblout.  We truncate r1's soft partition to 3 hits so reuse is observable
    (3 reused hits, not the 34 a fresh parse of 1.tabular would give)."""
    r1 = _collect(tmp_path / "r1", fasta_dir,
                  tblouts=[(1, 1, TESTDATA / "1.tabular")],
                  model_tree=[(1, 1, TESTDATA / "1.1.model.tree.fa")])
    assert r1.n_clusters == 1
    soft_lines = r1.final_soft.read_text().splitlines()
    assert len(soft_lines) == 34         # cluster 1.1 only

    prev_soft = tmp_path / "prev_soft"
    prev_soft.write_text("\n".join(soft_lines[:3]) + "\n")
    prev_used = tmp_path / "prev_used"
    prev_used.write_text("1.1\n")
    prev_comb = tmp_path / "prev_comb"
    prev_comb.write_text(r1.combined_cm_out.read_text())

    # round 2 carries only the NEW round's tblout; 1.1 comes from prev.
    r2 = run_collection(
        fasta_dir=fasta_dir,
        cmsearch_tblouts=[(2, 2, TESTDATA / "2.tabular")],
        model_tree_fa=[(1, 1, TESTDATA / "1.1.model.tree.fa"),
                       (2, 2, TESTDATA / "1.2.model.tree.fa")],
        params=CollectParams(cm_bitscore_sig=0.0),
        ci=2,
        prev_final_soft=prev_soft,
        prev_used_cmsearch=prev_used,
        prev_combined_cm=prev_comb,
        outdir=tmp_path / "r2",
    )
    merged = r2.final_hard_merged.read_text().splitlines()
    keys_11 = [ln.split()[0] for ln in merged if ln.split()[4] == "1.1"]
    keys_22 = [ln.split()[0] for ln in merged if ln.split()[4] == "2.2"]
    assert len(keys_11) == 3             # reused from truncated prev, not 34
    assert len(keys_22) == 4             # fresh from 2.tabular
    assert set(keys_11) == {ln.split()[0] for ln in soft_lines[:3]}
    # used_cmsearch = prev {1.1} + new {2.2}
    assert set(r2.final_used_cmsearch.read_text().split()) == {"1.1", "2.2"}
    # combined_cm_out accumulated: prev content as prefix + the new marker
    comb = r2.combined_cm_out.read_text()
    assert comb.startswith(prev_comb.read_text())
    assert "##.2.2" in comb


def test_ci_filters_to_last_round(fasta_dir, tmp_path):
    """``ci`` (perl $CI / $round_last): a cluster whose round exceeds ci is
    skipped entirely (not parsed, not marked used)."""
    res = _collect(tmp_path / "ci1", fasta_dir,
                   tblouts=[(1, 1, TESTDATA / "1.tabular"),
                            (2, 2, TESTDATA / "2.tabular")],
                   model_tree=[(1, 1, TESTDATA / "1.1.model.tree.fa"),
                               (2, 2, TESTDATA / "1.2.model.tree.fa")])
    assert res.final_used_cmsearch.read_text().split() == ["1.1"]
    names = {ln.split()[4]
             for ln in res.final_hard_merged.read_text().splitlines()}
    assert names == {"1.1"}              # 2.2 (round 2 > ci 1) skipped
    assert res.n_clusters == 1


# ---------------------------------------------------------------------------
# (c) merge path
# ---------------------------------------------------------------------------


def test_merge_duplicate_clusters(fasta_dir, tmp_path):
    """Two byte-identical clusters -> overlap ratio 1.0 > merge_cluster_ol
    (0.66) -> merged into a single final cluster."""
    res = _collect(tmp_path / "merge", fasta_dir,
                   tblouts=[(1, 1, TESTDATA / "1.tabular"),
                            (1, 2, TESTDATA / "1.tabular")])
    matrix = (res.results_dir / "partitions" / "final_overlap.matrix"
              ).read_text()
    assert "1.0(34/34)" in matrix        # full overlap recorded
    idxs = {ln.split()[5]
            for ln in res.final_hard_merged.read_text().splitlines()}
    assert idxs == {"1"}                 # one merged cluster
    assert res.n_clusters == 1


def _hit(seqid, start=1, stop=100, name="1.1", bitscore="50"):
    return CMHit(seqid=seqid, start=start, stop=stop, strand="+",
                 key=f"{seqid}#{start}#{stop}#+", bitscore=bitscore,
                 evalue="1e-10", name=name)


def test_do_overlap_matrix_direction(tmp_path):
    """Row i merges INTO column j.  1.1 has 4 hits (SEQ1-4), 1.2 has 8 hits
    (SEQ1-8): ol(1.1,1.2)=4/4=1.0 >= 0.66 but ol(1.2,1.1)=4/8=0.5 < 0.66, so
    only 1.1's cluster merges — under 1.2 (the column)."""
    hitlists = {
        "1.1": [_hit(f"SEQ{i}", name="1.1") for i in range(1, 5)],
        "1.2": [_hit(f"SEQ{i}", name="1.2") for i in range(1, 9)],
    }
    map_soft = {"1.1": "1.1", "1.2": "1.2"}
    merge_map = {"1.1": "1.1", "1.2": "1.2"}
    result = _do_overlap_matrix(hitlists, map_soft, tmp_path / "ol.matrix",
                                merge_map, 0.51, 0.66)
    assert result["1.1"] == "1.2"        # 1.1 merged under 1.2
    assert result["1.2"] == "1.2"


def test_filter_clusters_drops_small():
    """filterClusters: a merged parent with < min_cluster_size hits is
    dropped (its children go with it)."""
    hits = [_hit(f"SEQ{i}", name="1.1") for i in range(1, 5)]  # 4 hits
    merge_map = {"1.1": "1.1"}
    assert _filter_clusters(hits, merge_map, min_cluster_size=5) == {}
    assert _filter_clusters(hits, merge_map, min_cluster_size=4) == {"1.1": "1.1"}


def test_make_unique_hits_drops_redundant():
    """makeUniqueHits: among overlapping same-SEQID hits, a strictly
    higher-scoring hit wins; the lower one is dropped."""
    hits = [_hit("SEQ1", name="1.1", bitscore="88.9"),
            _hit("SEQ1", name="1.2", bitscore="50.0")]
    result = _make_unique_hits(hits, 0.51)
    assert len(result) == 1
    assert result[0].bitscore == "88.9"


# ---------------------------------------------------------------------------
# (d) unit tests — read_CM_tabfile_ext / getTrueLocation
# ---------------------------------------------------------------------------


def _tab_lines(path):
    with open(path) as fh:
        return [ln.rstrip("\n") for ln in fh if not ln.startswith("#")]


def test_read_cm_tabfile_bitscore_cutoff(fasta_dir):
    """sig=1 / bitscore cutoff: 1.tabular's 47 raw hits -> 34 with
    bitscore >= cm_min_bitscore=20, sorted by SEQID."""
    lines = _tab_lines(TESTDATA / "1.tabular")
    hits = _read_cm_tabfile(lines, "1.1", CollectParams(cm_bitscore_sig=1.0))
    assert len(hits) == 34
    assert all(float(h.bitscore) >= 20 for h in hits)
    seqids = [h.seqid for h in hits]
    assert seqids == sorted(seqids)      # stable SEQID sort


def test_read_cm_tabfile_evalue_cutoff(fasta_dir):
    """cut_type -> keep EVALUE <= cm_max_eval."""
    lines = _tab_lines(TESTDATA / "1.tabular")
    hits = _read_cm_tabfile(lines, "1.1",
                            CollectParams(cut_type=True, cm_max_eval=0.001))
    assert hits
    assert all(float(h.evalue) <= 0.001 for h in hits)


def test_read_cm_tabfile_sig_writes_scores_file(tmp_path):
    """cm_bitscore_sig < 1 -> all raw hits pre-sorted by bitscore desc and
    written to a .scores side file (the EVD-fitting R script that consumes it
    is commented out in the original); the return value is the filtered set."""
    lines = _tab_lines(TESTDATA / "1.tabular")
    scores = tmp_path / "1.1.tab.scores"
    hits = _read_cm_tabfile(lines, "1.1",
                            CollectParams(cm_bitscore_sig=0.0), scores)
    assert scores.exists()
    score_lines = scores.read_text().splitlines()
    assert len(score_lines) == len(lines)  # ALL raw hits (47), pre-filter
    vals = [float(x) for x in score_lines]
    assert vals == sorted(vals, reverse=True)   # bitscore-descending
    assert len(hits) == 34                      # filtered (bitscore >= 20)


def test_read_cm_tabfile_reverse_strand_swap():
    """mdl-from > mdl-to marks a reverse-strand hit: STRAND '-' and
    START/STOP swapped (all hits are treated on the + strand)."""
    #            0      1   2    3   4    5     6    7     8     9  10  11  12   13   14     15
    line = "SEQ1 - ds - cm 73 1 10 50 + no 1 0.5 0.0 88.9 1.2e-150"
    hits = _read_cm_tabfile([line], "1.1", CollectParams(cm_bitscore_sig=1.0))
    assert len(hits) == 1
    h = hits[0]
    assert h.strand == "-"
    assert h.start == 50 and h.stop == 10   # swapped from fields [7]/[8]
    assert h.key == "SEQ1#50#10#-"


def test_get_true_location_miss_passthrough():
    frag = str2frag("SEQ1#1#10#+")
    assert _get_true_location("SEQ1 MISS", "A" * 10, frag) == "SEQ1 MISS"


def test_get_true_location_length_mismatch():
    frag = str2frag("SEQ1#1#10#+")
    loc = "chr1:100-110:+"             # loc_len 10 != len(seq) 5
    assert _get_true_location(loc, "ACGTA", frag) == loc


def test_get_true_location_plus_strand():
    frag = str2frag("SEQ1#1#10#+")     # start=1, stop=10
    seq = "A" * 10                     # loc_len 10 == len(seq)
    # ent[2] "+": pos0 = 100 + 1 - 1 = 100; pos1 = 100 + 10 - 1 = 109
    assert _get_true_location("chr1:100-110:+", seq, frag) == "chr1:100-109:+"


def test_get_true_location_minus_strand_bug():
    """Reproduced verbatim: the ``-``-strand branch uses ``$hit->{END}``,
    which str2frag never sets (perl undef -> 0), so pos0 = pos1 - 1."""
    frag = str2frag("SEQ1#1#10#-")     # strand "-", loc strand "-"
    seq = "A" * 10
    # ent[2] "-": pos0 = pos1 - END(0) - 1 = 110 - 1 = 109; pos1 = 109+10-1 = 118
    # new_strand "+": frag.strand "-" == ent[2] "-"
    assert _get_true_location("chr1:100-110:-", seq, frag) == "chr1:109-118:+"