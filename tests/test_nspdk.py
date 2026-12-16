"""Tests for the NSPDK stages (sparseVect + candidateClusters port).

Byte-exact regressions against the GraphClust Galaxy test data:

  reference/galaxytools/tools/GraphClust/NSPDK/test-data/
    1.group.gspan.bz2                     (10-seq RNAshapes-flavor gspan)
    SVECTOR/data.svector                  (expected sparseVect output)
    1.data.gspan                          (binary svector used as candidateClusters input)
    data.fasta / data.names               (92 fragments)
    SVECTOR/data.svector.1.fast_cluster{,_sim}   (expected candidateClusters output)

The NSPDK-binary regressions are skipped when the binary is not on PATH.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from graphclust2.stages.nspdk import (
    NspdkParams,
    candidate_clusters,
    found_clusters,
    fragment_overlap,
    make_blacklist,
    parse_sim_triple,
    read_fast_cluster,
    read_fragments,
    sparse_vect,
    str2frag,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "NSPDK"
    / "test-data"
)

HAS_NSPDK = shutil.which("NSPDK") is not None
requires_nspdk = pytest.mark.skipif(not HAS_NSPDK, reason="NSPDK binary not available")


# ---------------------------------------------------------------------------
# unit tests: fragment parsing / overlap / partition helpers
# ---------------------------------------------------------------------------


def test_str2frag():
    f = str2frag("SEQ1#5#15#+")
    assert f.seqid == "SEQ1"
    assert f.start == 5
    assert f.stop == 15
    assert f.strand == "+"
    assert f.key == "SEQ1#5#15#+"
    assert f.length == 11

    # whitespace is stripped first
    assert str2frag(" SEQ2#1#100#- ").key == "SEQ2#1#100#-"

    with pytest.raises(ValueError):
        str2frag("SEQ1#5#15")  # only 3 parts
    with pytest.raises(ValueError):
        str2frag("SEQ1#5#x#15#+")  # non-numeric positions


def test_fragment_overlap_basic():
    # two identical fragments on the same seq -> ratio 1.0
    a = str2frag("SEQ1#1#10#+")
    b = str2frag("SEQ1#1#10#+")
    ovs = fragment_overlap([a], [b], 0.2, ignore_strand=True)
    assert len(ovs) == 1
    assert ovs[0][0] == 0 and ovs[0][1] == 0
    assert ovs[0][2] == 1.0


def test_fragment_overlap_partial():
    # SEQ1#1#20 and SEQ1#11#30: overlap 10..20 = 10nt, ref len 20 -> 0.5
    a = str2frag("SEQ1#1#20#+")
    b = str2frag("SEQ1#11#30#+")
    ovs = fragment_overlap([a], [b], 0.2, ignore_strand=True)
    assert len(ovs) == 1
    assert ovs[0][2] == 0.5

    # below cutoff -> dropped (0.1 / 20 = 0.05 < 0.2)
    c = str2frag("SEQ1#1#20#+")
    d = str2frag("SEQ1#19#50#+")  # overlap 19..20 = 2nt, ref 20 -> 0.1
    assert fragment_overlap([c], [d], 0.2, ignore_strand=True) == []

    # exactly at the rounded cutoff 0.20 passes (perl compares the %.2f string)
    e = str2frag("SEQ1#1#20#+")
    f = str2frag("SEQ1#17#40#+")  # overlap 17..20 = 4nt, ref 20 -> 0.2
    ovs = fragment_overlap([e], [f], 0.2, ignore_strand=True)
    assert len(ovs) == 1


def test_fragment_overlap_different_seq():
    a = str2frag("SEQ1#1#10#+")
    b = str2frag("SEQ2#1#10#+")
    assert fragment_overlap([a], [b], 0.2, ignore_strand=True) == []


def test_fragment_overlap_strand_aware():
    a = str2frag("SEQ1#1#10#+")
    b = str2frag("SEQ1#1#10#-")
    # strand-aware: no overlap; ignore_strand: overlap
    assert fragment_overlap([a], [b], 0.2, ignore_strand=False) == []
    assert len(fragment_overlap([a], [b], 0.2, ignore_strand=True)) == 1


def test_fragment_overlap_moving_pointer():
    # fragments on several seqs, unsorted input — the two-pointer scan must
    # still find all overlapping pairs regardless of input order
    hits = [
        str2frag("SEQ3#5#15#+"),
        str2frag("SEQ1#1#100#+"),
        str2frag("SEQ2#10#20#+"),
    ]
    data = [
        str2frag("SEQ1#50#150#+"),  # overlaps SEQ1 hit (50..100 / 100 -> 0.51)
        str2frag("SEQ2#1#30#+"),    # overlaps SEQ2 hit (10..20 / 30 -> 0.33)
        str2frag("SEQ3#12#25#+"),   # overlaps SEQ3 hit (12..15 / 13 -> 0.23)
        str2frag("SEQ4#1#10#+"),    # no hit on SEQ4
    ]
    ovs = fragment_overlap(hits, data, 0.2, ignore_strand=True)
    # one overlap per matching seq, none for SEQ4; ratios:
    # SEQ1: 51/100=0.51, SEQ2: 11/11=1.0, SEQ3: 4/11=0.36
    assert len(ovs) == 3
    assert {ov[2] for ov in ovs} == {0.51, 1.0, 0.36}


def test_found_clusters(tmp_path):
    part = tmp_path / "final_soft"
    part.write_text(
        "SEQ1#1#100#+ 0.9 1.2 1.1\n"  # round 1, cluster 1
        "SEQ2#1#100#+ 0.8 0.5 2.3\n"  # round 2, cluster 3
        "SEQ3#1#100#+ 0.7 0.3 2.5\n"  # round 2, cluster 5
        "SEQ4#1#100#+ 0.1 0.1 0.9\n"  # no cluster hit
    )
    assert found_clusters(part, 1) == ["1"]
    assert found_clusters(part, 2) == ["3", "5"]
    assert found_clusters(part, 3) == []


def test_make_blacklist(tmp_path):
    names = tmp_path / "data.names"
    names.write_text(
        "1 SEQ1#1#100#+ ORIGID s1 ORIGHEAD h1\n"
        "2 SEQ1#50#150#+ ORIGID s1 ORIGHEAD h1\n"
        "3 SEQ2#1#100#+ ORIGID s2 ORIGHEAD h2\n"
        "4 SEQ2#80#180#+ ORIGID s2 ORIGHEAD h2\n"
    )
    # soft partition: hit SEQ1#60#160 overlaps data frags 1 (41/100=0.41)
    # and 2 (91/101=0.90); hit SEQ2#10#110 overlaps frags 3 (91/100=0.91)
    # and 4 (31/101=0.31) — all four pass the 0.2 cutoff
    part = tmp_path / "final_soft"
    part.write_text(
        "SEQ1#60#160#+ 0.9 1.1 1.1\n"
        "SEQ2#10#110#+ 0.8 1.2 1.2\n"
    )
    out = tmp_path / "hits"
    bl = make_blacklist(names, part, 0.2, out)
    assert bl == [1, 2, 3, 4]
    assert out.read_text() == "1\n2\n3\n4\n"


def test_read_fragments(tmp_path):
    names = tmp_path / "data.names"
    names.write_text(
        "3 SEQ2#1#100#+ ORIGID s2 ORIGHEAD h2\n"
        "1 SEQ1#1#100#+ ORIGID s1 ORIGHEAD h1\n"
    )
    frags = read_fragments(names)
    # sorted by SEQID (perl cmp), values preserved
    assert [f.seqid for f in frags] == ["SEQ1", "SEQ2"]
    assert [f.value for f in frags] == [1, 3]


def test_parse_sim_triple():
    assert parse_sim_triple("3:7:0.426717") == (3, 7, 0.426717)


# ---------------------------------------------------------------------------
# byte-exact regressions (require the NSPDK binary)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "params",
    [NspdkParams(max_rad=3, max_dist_relations=3)],
)
@requires_nspdk
def test_sparse_vect_regression(tmp_path, params):
    """sparseVect on the test gspan reproduces SVECTOR/data.svector."""
    out = sparse_vect(
        TESTDATA / "1.group.gspan.bz2",
        tmp_path / "data.svector",
        params,
        tmp_path / "work",
        data_fasta=TESTDATA / "data.fasta",
    )
    expected = (TESTDATA / "SVECTOR" / "data.svector").read_bytes()
    assert out.read_bytes() == expected


@requires_nspdk
def test_candidate_clusters_regression(tmp_path):
    """candidateClusters (round 1, test params) reproduces the expected
    fast_cluster / fast_cluster_sim files byte-for-byte."""
    params = NspdkParams(
        max_rad=3,
        max_dist_relations=3,
        knn=20,
        ensf=5,
        nhf=500,
        nhf_max=1000,
        nhf_step=25,
        num_clusters=100,
        no_cache=True,
        usn=True,
        oc=True,
    )
    res = candidate_clusters(
        data_fasta=TESTDATA / "data.fasta",
        data_names=TESTDATA / "data.names",
        svector=TESTDATA / "1.data.gspan",
        params=params,
        workdir=tmp_path / "work",
        ci=1,
    )
    assert res.started
    assert res.num_candidates == 2  # the expected file has 2 cluster lines
    assert res.blacklist is not None and res.blacklist.stat().st_size == 0

    expected_fc = (TESTDATA / "SVECTOR" / "data.svector.1.fast_cluster").read_bytes()
    expected_sim = (TESTDATA / "SVECTOR" / "data.svector.1.fast_cluster_sim").read_bytes()
    assert res.fast_cluster.read_bytes() == expected_fc
    assert res.fast_cluster_sim.read_bytes() == expected_sim

    # structural sanity: every line starts with the center, has 92 unique
    # fragment indices (1..92), and the sim file has C(20,2) triples per line
    rows = read_fast_cluster(res.fast_cluster)
    sim_rows = [line.split() for line in res.fast_cluster_sim.read_text().splitlines()]
    for row, sim_row in zip(rows, sim_rows):
        ids = [int(x) for x in row]
        assert len(ids) == 92
        assert sorted(ids) == list(range(1, 93))
        assert len(sim_row) == 20 * 19 // 2
        for triple in sim_row:
            i1, i2, score = parse_sim_triple(triple)
            assert 1 <= i1 <= 92 and 1 <= i2 <= 92
            assert 0.0 <= score <= 1.0

# ---------------------------------------------------------------------------
# resume guards
# ---------------------------------------------------------------------------


def test_sparse_vect_resume_skip(tmp_path):
    """An existing non-empty out_svector short-circuits sparse_vect."""
    out = tmp_path / "data.svector"
    out.write_bytes(b"\x00\x01 sentinel")
    # the gspan input does not exist — a guard miss would fail in
    # _decompress_to, proving the skip happened before any work
    res = sparse_vect(
        tmp_path / "missing.gspan", out, NspdkParams(), tmp_path / "work"
    )
    assert res == out
    assert out.read_bytes() == b"\x00\x01 sentinel"
    assert not (tmp_path / "work").exists()


def test_sparse_vect_force_reruns(tmp_path):
    """force=True ignores the existing output (and fails on missing input,
    proving the stage actually re-ran)."""
    out = tmp_path / "data.svector"
    out.write_bytes(b"stale")
    with pytest.raises((FileNotFoundError, RuntimeError)):
        sparse_vect(
            tmp_path / "missing.gspan", out, NspdkParams(),
            tmp_path / "work", force=True,
        )


def test_candidate_clusters_resume_skip(tmp_path):
    """Cached fast_cluster outputs short-circuit the NSPDK invocation."""
    wd = tmp_path / "NSPDK" / "1"
    wd.mkdir(parents=True)
    fasta = tmp_path / "data.fasta"
    fasta.write_text(">s1\nACGU\n>s2\nACGU\n>s3\nACGU\n")
    names = tmp_path / "data.names"
    names.write_text("1 s1#1#4#+\n2 s2#1#4#+\n3 s3#1#4#+\n")
    svector = tmp_path / "data.svector"
    svector.write_bytes(b"\x00")
    fc = wd / "data.svector.1.fast_cluster"
    fcs = wd / "data.svector.1.fast_cluster_sim"
    fc.write_text("1 2 3\n4 5 6\n")
    fcs.write_text("1 2 0.9\n4 5 0.8\n")

    res = candidate_clusters(fasta, names, svector, NspdkParams(), wd, ci=1)
    assert res.fast_cluster == fc
    assert res.fast_cluster_sim == fcs
    assert res.num_candidates == 2
    assert res.started


def test_candidate_clusters_resume_zero_byte_reruns(tmp_path, monkeypatch):
    """A 0-byte cached output (interrupted NSPDK) does NOT short-circuit —
    the stage must proceed to re-invoke NSPDK."""
    wd = tmp_path / "NSPDK" / "1"
    wd.mkdir(parents=True)
    fasta = tmp_path / "data.fasta"
    fasta.write_text(">s1\nACGU\n>s2\nACGU\n>s3\nACGU\n")
    names = tmp_path / "data.names"
    names.write_text("1 s1#1#4#+\n2 s2#1#4#+\n3 s3#1#4#+\n")
    svector = tmp_path / "data.svector"
    svector.write_bytes(b"\x00")
    (wd / "data.svector.1.fast_cluster").write_text("")
    (wd / "data.svector.1.fast_cluster_sim").write_text("")

    invoked = []

    def fake_run_cmd(cmd, *args, **kwargs):
        invoked.append(cmd)

        class _R:
            returncode = 0
            stdout = ""
            stderr = ""

        return _R()

    monkeypatch.setattr("graphclust2.stages.nspdk.run_cmd", fake_run_cmd)
    res = candidate_clusters(fasta, names, svector, NspdkParams(), wd, ci=1)
    # the guard must NOT have skipped: NSPDK was re-invoked even though
    # 0-byte cached outputs were present
    assert invoked and "NSPDK" in invoked[0][0]
    assert res.num_candidates == 0
    assert res.started
