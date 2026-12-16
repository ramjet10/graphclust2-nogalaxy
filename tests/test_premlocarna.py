"""Regression tests for the preMlocarna/pgma stage (``newpreMlocarna.pl`` port).

Byte-exact regression against the GraphClust Galaxy test data:

  reference/galaxytools/tools/GraphClust/PrepareForMlocarna/test-data/
    data.fasta                        (92 fragments, id == position)
    data.map                          (fragment coordinate map)
    data.svector.1.fast_cluster       (2 candidate clusters, 92 fields each)
    data.svector.1.fast_cluster_sim   (C(20,2) similarity triples per cluster)
    CLUSTER/1.{1,2}.center.fa         (expected kNN fasta subsets)
    CLUSTER/1.{1,2}.matrix.tree       (expected column-aligned kernel matrix)
    CLUSTER/1.{1,2}.tree              (expected WPGMA newick)
    CLUSTER/1.{1,2}.cmfinder.fa       (expected merged extension fasta)

The test data uses knn=20 (the tool default; the workflow itself runs
knn=10), so ``run_pre_mlocarna`` is invoked with ``knn=20``.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from graphclust2.stages.premlocarna import (
    load_fasta_tables,
    make_col,
    matrix_blacklist_overlap_frags,
    merge_frags,
    numeric_sorted,
    perl_numeric,
    read_subset,
    run_pre_mlocarna,
    sim2matrix,
    write_subset_frags,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "PrepareForMlocarna"
    / "test-data"
)

KNN = 20


def _first_diff(got: str, expected: str) -> str:
    for i, (a, e) in enumerate(zip(got, expected)):
        if a != e:
            return f"pos {i}: got {a!r} expected {e!r}"
    return "length mismatch"


# ---------------------------------------------------------------------------
# full-stage byte-exact regression
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def pipeline_out(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("premlocarna") / "CLUSTER"
    run_pre_mlocarna(
        fast_cluster=TESTDATA / "data.svector.1.fast_cluster",
        data_fasta=TESTDATA / "data.fasta",
        fast_cluster_sim=TESTDATA / "data.svector.1.fast_cluster_sim",
        data_map=TESTDATA / "data.map",
        knn=KNN,
        ci=1,
        cluster_dir=out,
    )
    return out


def _check(pipeline_out: Path, clus: str, name: str):
    got = (pipeline_out / f"{clus}.{name}").read_text()
    expected = (TESTDATA / "CLUSTER" / f"{clus}.{name}").read_text()
    assert got == expected, f"{clus}.{name}: {_first_diff(got, expected)}"


def test_center_fa_cluster1(pipeline_out: Path):
    _check(pipeline_out, "1.1", "center.fa")


def test_center_fa_cluster2_consistency(pipeline_out: Path):
    """The bundled ``CLUSTER/1.2.center.fa`` is stale: it contains cluster 1's
    members (identical to ``1.1.center.fa``), while ``1.2.tree`` /
    ``1.2.matrix.tree`` / ``1.2.cmfinder.fa`` are consistent with cluster 2
    (the second ``fast_cluster`` line) — the Galaxy test assertion for this
    file cannot pass with the bundled inputs.  We therefore check our output
    independently: ids == first knn fields of line 2, sequences == data.fasta.
    """
    got = (pipeline_out / "1.2.center.fa").read_text().splitlines()
    fc_line2 = (TESTDATA / "data.svector.1.fast_cluster").read_text().splitlines()[1]
    expected_ids = numeric_sorted(fc_line2.split()[:KNN])
    got_ids = [h.split()[0][1:] for h in got if h.startswith(">")]
    assert got_ids == expected_ids
    assert expected_ids[0] == "1"  # cluster 2's smallest member (file says 7!)

    # sequences match data.fasta for every id
    fasta = load_fasta_tables(TESTDATA / "data.fasta")
    for block in "\n".join(got).split("\n>"):
        block = block.lstrip(">")
        if not block.strip():
            continue
        lines = block.splitlines()
        fid = lines[0].split()[0]
        assert lines[1] == fasta.seqs[fid]


@pytest.mark.parametrize("clus", ["1.1", "1.2"])
def test_matrix_tree(pipeline_out: Path, clus: str):
    _check(pipeline_out, clus, "matrix.tree")


@pytest.mark.parametrize("clus", ["1.1", "1.2"])
def test_tree(pipeline_out: Path, clus: str):
    _check(pipeline_out, clus, "tree")


@pytest.mark.parametrize("clus", ["1.1", "1.2"])
def test_cmfinder_fa(pipeline_out: Path, clus: str):
    _check(pipeline_out, clus, "cmfinder.fa")


def test_intermediates(pipeline_out: Path):
    """Auxiliary outputs exist and carry the expected shape/content."""
    # center.ids = first knn fields of the fast_cluster line, unsorted
    ids_line = (pipeline_out / "1.1.center.ids").read_text().split()
    fc_line = (TESTDATA / "data.svector.1.fast_cluster").read_text().splitlines()[0]
    assert ids_line == fc_line.split()[:KNN]
    assert len(ids_line) == KNN

    # center.ids.ext = first 3*knn fields
    ids_ext = (pipeline_out / "1.1.center.ids.ext").read_text().split()
    assert ids_ext == fc_line.split()[: 3 * KNN]

    # names = numeric sort of center.ids, one per line
    names = (pipeline_out / "1.1.names").read_text().split()
    assert names == sorted(ids_line, key=perl_numeric)
    assert names[0] == "7" and names[-1] == "54"

    # center.sim = the whole similarity line, re-joined with single spaces
    sim = (pipeline_out / "1.1.center.sim").read_text()
    sim_fields = sim.split()
    assert len(sim_fields) == KNN * (KNN - 1) // 2
    assert sim == " ".join(sim_fields) + "\n"

    # center.frags: "{id} {frag-key}", numerically sorted
    frags = (pipeline_out / "1.1.center.frags").read_text().splitlines()
    assert frags[0] == "7 SEQ7#1#83#+"
    assert len(frags) == KNN

    # matrix.kernel: single-space rows, zero diagonal
    kernel = (pipeline_out / "1.1.matrix.kernel").read_text().splitlines()
    assert len(kernel) == KNN
    for i, row in enumerate(kernel):
        vals = row.split()
        assert vals[i] == "0"

    # kernel.ol == matrix.tree (the original does `cp`)
    assert (pipeline_out / "1.1.matrix.kernel.ol").read_text() == (
        pipeline_out / "1.1.matrix.tree"
    ).read_text()

    # model.tree.fa is the center subset re-read from center.fa
    assert (pipeline_out / "1.1.model.tree.fa").read_text() == (
        pipeline_out / "1.1.center.fa"
    ).read_text()

    # pp.DONE marker exists
    assert (pipeline_out / "1.1.pp.DONE").exists()


# ---------------------------------------------------------------------------
# unit tests
# ---------------------------------------------------------------------------


def test_numeric_sorted():
    assert numeric_sorted(["10", "9", "1"]) == ["1", "9", "10"]
    assert numeric_sorted(["1.1", "10.1", "2.1"]) == ["1.1", "2.1", "10.1"]
    assert perl_numeric("7abc") == 7.0


def test_read_subset(tmp_path: Path):
    f = tmp_path / "in.txt"
    f.write_text("a b c\n d  e \nf\n")
    assert read_subset(f, 1) == ["a", "b", "c"]
    assert read_subset(f, 1, 2) == ["a", "b"]
    assert read_subset(f, 2) == ["d", "e"]  # whitespace runs collapsed
    assert read_subset(f, 99) == []


def test_sim2matrix():
    ids = ["2", "1", "3"]
    sim = "1:2:0.9 1:3:0.5 2:3:0.4\n"
    m = sim2matrix(sim, ids)
    # columns follow the numerically sorted ids [1, 2, 3]
    assert m == [
        ["0", "0.9", "0.5"],
        ["0.9", "0", "0.4"],
        ["0.5", "0.4", "0"],
    ]


def test_sim2matrix_wrong_entry_count():
    with pytest.raises(ValueError, match="incorrect number of entries"):
        sim2matrix("1:2:0.9 1:3:0.5\n", ["1", "2", "3"])


def test_make_col():
    text = "0 0.5\n1.25 0\n"
    # col0 max len 4 ("1.25"), col1 max len 3 ("0.5") -> widths 6 and 5
    assert make_col(text) == "0     0.5  \n1.25  0    \n"


def test_matrix_blacklist_overlap_frags():
    # fragments 1 and 2 overlap by 21/100 = 0.21 >= 0.1 -> blacklisted
    map_file_lines = [
        "1 SEQ1#1#100#+\n",
        "2 SEQ1#80#180#+\n",
        "3 SEQ2#1#100#+\n",
    ]
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        mp = Path(td) / "data.map"
        mp.write_text("".join(map_file_lines))
        from graphclust2.stages.nspdk import read_fragments

        frags = read_fragments(mp)
    matrix = [
        ["0", "0.9", "0.5"],
        ["0.9", "0", "0.4"],
        ["0.5", "0.4", "0"],
    ]
    out = matrix_blacklist_overlap_frags(matrix, ["1", "2", "3"], frags, 0.1, 6)
    # min nonzero = 0.4 -> forced to 0 -> blacklist value 0
    rows = [line.rstrip("\n") for line in out.splitlines()]
    # unpadded content check (ignore column alignment padding)
    assert rows[0].split() == ["0.000000", "0", "0.500000"]
    assert rows[1].split() == ["0", "0.000000", "0.400000"]
    assert rows[2].split() == ["0.500000", "0.400000", "0.000000"]


def test_merge_frags_no_overlap():
    tables = load_fasta_tables(TESTDATA / "data.fasta")
    ids = [str(i) for i in range(1, 21)]
    subset = type(tables)(
        seqs={i: tables.seqs[i] for i in ids},
        order=ids,
        headers={i: tables.headers[i] for i in ids},
        meta={i: tables.meta[i] for i in ids},
    )
    merged = merge_frags(subset)
    # every fragment has a distinct SEQID -> no merging, ids get ".1"
    assert sorted(merged.order, key=perl_numeric) == [
        f"{i}.1" for i in range(1, 21)
    ]
    assert merged.headers["1.1"] == (
        "SEQ1#1#120#+ MERGED 1:SEQ1#1#120#+ "
        "ORIGID RF00001_rep.0_AL096764.11/46123-46004_1 ORIGHEAD RF00001_rep.0"
    )
    assert merged.seqs["1.1"] == tables.seqs["1"]


def test_merge_frags_with_overlap(tmp_path: Path):
    # two overlapping fragments of one sequence merge into one
    seq1 = "A" * 100
    seq2 = "C" * 100
    fasta = tmp_path / "in.fa"
    fasta.write_text(
        f">1 SEQ1#1#100#+ ORIGID ID1 ORIGHEAD H1\n{seq1}\n"
        f">2 SEQ1#71#170#+ ORIGID ID2 ORIGHEAD H2\n{seq2}\n"
    )
    tables = load_fasta_tables(fasta)
    merged = merge_frags(tables)
    assert sorted(merged.order, key=perl_numeric) == ["1.1"]
    rec = merged.seqs["1.1"]
    assert rec == seq1[:70] + seq2  # substr(seq1, 0, 71-1) + seq2
    # header = KEY MERGED MERGED_STR ORIGID... (the trailing part comes from
    # perl's /(ORIGID.*)$/ capture)
    assert merged.headers["1.1"] == (
        "SEQ1#1#170#+ MERGED 1:SEQ1#1#100#+;2:SEQ1#71#170#+ "
        "ORIGID ID1 ORIGHEAD H1"
    )


def test_write_subset_frags_position_check(tmp_path: Path):
    fasta = tmp_path / "in.fa"
    fasta.write_text(">5 SEQ5#1#50#+ ORIGHEAD H\n" + "A" * 50 + "\n")
    tables = load_fasta_tables(fasta)
    out = tmp_path / "out.frags"
    with pytest.raises(ValueError, match="not at pos"):
        write_subset_frags(tables, ["5"], out)  # id 5 not at position 5


def test_load_fasta_tables_duplicate_id(tmp_path: Path):
    fasta = tmp_path / "in.fa"
    fasta.write_text(">1 A\nAAA\n>1 B\nBBB\n")
    with pytest.raises(ValueError, match="multiple sequence id"):
        load_fasta_tables(fasta)

def test_pre_mlocarna_resume_skip(tmp_path: Path):
    """A cluster whose last artifact (cmfinder.fa) exists is not rewritten."""
    cluster_dir = tmp_path / "CLUSTER"
    cluster_dir.mkdir()
    data_fasta = tmp_path / "data.fasta"
    data_fasta.write_text(">1\nACGU\n>2\nACGU\n>3\nACGU\n")
    fc = tmp_path / "fast_cluster"
    fc.write_text("1 2 3\n")
    fcs = tmp_path / "fast_cluster_sim"
    fcs.write_text("1 2 0.9\n1 3 0.8\n2 3 0.7\n")
    data_map = tmp_path / "data.map"
    data_map.write_text("1 1#1#4#+\n2 2#1#4#+\n3 3#1#4#+\n")

    # pre-existing artifacts for cluster 1.1 — center.ids carries a sentinel
    (cluster_dir / "1.1.cmfinder.fa").write_text(">1\nACGU\n")
    sentinel = cluster_dir / "1.1.center.ids"
    sentinel.write_text("SENTINEL\n")

    run_pre_mlocarna(fc, data_fasta, fcs, data_map, knn=2, ci=1,
                     cluster_dir=cluster_dir)
    assert sentinel.read_text() == "SENTINEL\n"
    # no other artifact was (re)created for the skipped cluster
    assert not (cluster_dir / "1.1.center.fa").exists()
    assert not (cluster_dir / "1.1.matrix.tree").exists()
