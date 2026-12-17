"""Regression tests for the LocARNA best-subtree stage.

Byte-exact regression against the GraphClust Galaxy test data is impossible
here: the expected ``best_subtree.aln`` was produced by LocARNA 1.8.10 while
the pinned ``mlocarna`` is 2.0.1 (different CLUSTALW banner and potentially
different alignment).  Instead the tests

1. cross-check the pure porting targets against the *real* perl implementations
   (``scripts/smoke_locarna.py`` verified tree parsing and ``scoreAln.pl``
   MPI byte-for-byte; the verified values are pinned here),
2. run the full stage with the real mlocarna/RNAalifold/RNAz binaries on the
   test data and assert structural invariants plus internal consistency
   (the winning ``MODEL/best_subtree.aln`` must be byte-identical to one of
   the harvested ``SUBTREES`` intermediates, sequences must match the centre
   FASTA ungapped, ranking must be consistent, ...).

Test data: ``reference/galaxytools/tools/GraphClust/LocARNAGraphClust/
test-data/`` — a single candidate cluster (20 fragments) with its kernel
tree (4 maximal 3..7-leaf subtrees), kernel matrix and fragment map.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import pytest

from graphclust2.stages.locarna import (
    MIN_SEQS,
    MAX_SEQS,
    SubtreeNode,
    check_node_overlap,
    get_matrix_sum,
    get_node_info,
    get_node_leafs,
    get_rnaz_scores,
    get_subtrees,
    newick_tree_to_postorder2,
    read_clustalw_alignment,
    read_clustalw_alnloh,
    run_locarna_best_subtree,
    score_aln_mpi,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "LocARNAGraphClust"
    / "test-data"
)

HAS_TOOLS = all(
    shutil.which(b) is not None for b in ("mlocarna", "RNAalifold", "RNAz")
)
requires_tools = pytest.mark.skipif(
    not HAS_TOOLS, reason="mlocarna/RNAalifold/RNAz binaries not available"
)

# cross-verified against the real perl (scripts/smoke_locarna.py)
TREE_LEAVES = "54:53:51:52:37:7:23:16:10:15:46:35:28:17:18:30:33:32:31:9"
MAXIMAL_SUBTREES = {
    2: "54:53:51:52:37:7",
    13: "23:16:10:15",
    21: "46:35:28:17:18:30",
    32: "33:32:31:9",
}


# ---------------------------------------------------------------------------
# newick parsing
# ---------------------------------------------------------------------------


def test_parser_testdata_tree():
    tree_str = (TESTDATA / "1.1.tree").read_text().splitlines()[0]
    tree = newick_tree_to_postorder2(tree_str)
    assert len(tree) == 39  # 20 leaves + 19 internal (binary)

    childs, nodes = get_node_leafs(tree, 0)
    assert ":".join(childs) == TREE_LEAVES
    assert len(nodes) == 39

    used = get_subtrees(tree, MIN_SEQS, MAX_SEQS)
    maximal = sorted(i for i in used if used[i] == i)
    assert maximal == [2, 13, 21, 32]
    for sub_id, leafs in MAXIMAL_SUBTREES.items():
        assert ":".join(get_node_leafs(tree, sub_id)[0]) == leafs


def test_parser_trailing_semicolon_and_root_quirk():
    # node id 0 is falsy in perl -> the root is never attached to a parent
    tree = newick_tree_to_postorder2("((1,2),3);")
    assert len(tree) == 5  # ids 0..4
    childs, nodes = get_node_leafs(tree, 0)
    assert childs == ["1", "2", "3"]
    # no node lists 0 among its childs (root unattached)
    assert all(0 not in n.childs for n in tree.values())


def test_parser_internal_node_label():
    # mlocarna result.tree style: "((1,2),(3,4))16:1286.222;"
    tree = newick_tree_to_postorder2("((1,2),(3,4))16:1286.222;")
    assert len(tree) == 7  # 4 leaves + 3 internal; the label is consumed
    childs, _ = get_node_leafs(tree, 0)
    assert childs == ["1", "2", "3", "4"]


def test_parser_single_leaf_tree():
    # a 1-sequence candidate cluster yields a bare single-leaf tree ("822:0");
    # perl's $last[$#last] is undef there and the autovivified dummy parent is
    # never queried — the port must not raise IndexError, the leaf simply stays
    # unattached and no maximal subtree is found
    tree = newick_tree_to_postorder2("822:0")
    assert len(tree) == 1
    node = tree[0]
    assert node.leaf and node.name == "822"
    childs, nodes = get_node_leafs(tree, 0)
    assert childs == ["822"]
    assert nodes == [0]
    assert get_subtrees(tree, MIN_SEQS, MAX_SEQS) == {}


def test_parser_unbalanced_raises():
    with pytest.raises(ValueError, match="Parse error"):
        newick_tree_to_postorder2("()))")
    # faithful quirk: the original never checks the bracket count at EOF, so
    # an unclosed prefix parses "successfully" (brcount simply stays positive)
    assert len(newick_tree_to_postorder2("((1,2)")) == 4


def test_get_node_leafs_nonbinary_raises():
    # the original silently recurses into undefined children; the port raises
    tree = newick_tree_to_postorder2("((1,2,3),4);")
    root = tree[0]
    assert len(root.childs) == 2  # ((1,2,3)) and (4)
    inner = root.childs[0]
    assert len(tree[inner].childs) == 3
    with pytest.raises(ValueError, match="binary tree"):
        get_node_leafs(tree, inner)


def test_get_subtrees_out_of_range_root():
    tree = newick_tree_to_postorder2("((((1,2),(3,4)),(5,(6,7))),(8,9));")
    # root has 9 leaves -> out of range; the 7-leaf descendant is maximal
    used = get_subtrees(tree, MIN_SEQS, MAX_SEQS)
    maximal = sorted(i for i in used if used[i] == i)
    assert len(maximal) == 1
    leafs, _ = get_node_leafs(tree, maximal[0])
    assert len(leafs) == 7


# ---------------------------------------------------------------------------
# CLUSTALW reading
# ---------------------------------------------------------------------------


def test_read_clustalw_alignment_testdata():
    aln, names, header = read_clustalw_alignment(
        (TESTDATA / "best_subtree.aln").read_text()
    )
    assert header is True
    assert names == ["18", "17", "28", "46", "35", "30"]
    assert all(len(aln[n]) == 73 for n in names)


def test_read_clustalw_alignment_no_header():
    aln, names, header = read_clustalw_alignment("a ACGT\nb ACGA\n")
    assert header is False  # first line still scanned as a sequence line
    assert names == ["a", "b"]
    with pytest.raises(ValueError, match="Missing CLUSTAL header"):
        read_clustalw_alnloh(TESTDATA / "1.1.tree")  # not a CLUSTALW file


def test_read_clustalw_alignment_multiblock_concat():
    text = (
        "CLUSTAL W test\n"
        "\n"
        "seq1    ACGT\n"
        "seq2    ACGT\n"
        "\n"
        "seq1    AAAA\n"
        "seq2    AAAA\n"
    )
    aln, names, header = read_clustalw_alignment(text)
    assert header and names == ["seq1", "seq2"]
    assert aln["seq1"] == "ACGTAAAA"  # blocks concatenated per name


# ---------------------------------------------------------------------------
# scoreAln.pl port (cross-verified against the real perl: MPI 0.6895)
# ---------------------------------------------------------------------------


def test_score_aln_mpi_testdata():
    assert score_aln_mpi(TESTDATA / "best_subtree.aln") == "0.6895"


def test_score_aln_mpi_multiblock_key_quirk(tmp_path):
    # the "{cnt}.{name}" keys collide across blocks (cnt resets on blank
    # lines), so both blocks' sequences end up concatenated under the same
    # keys -- a faithful reproduction of the original's latent bug.
    # (the banner needs >= 3 tokens: exactly-two-token banners like
    # "CLUSTAL W test" match the sequence regex and become a "sequence")
    aln = tmp_path / "multi.aln"
    aln.write_text(
        "CLUSTAL W --- test\n"
        "\n"
        "seq1    ACGT-\n"
        "seq2    ACGTA\n"
        "\n"
        "seq1    ACGTA\n"
        "seq2    ACGTT\n"
    )
    # keys "1.seq1"="ACGT-ACGTA", "2.seq2"="ACGTAACGTT";
    # 10 columns, 1 pair: 8 matches (the "-"/A and A/T columns miss) -> 0.8
    assert score_aln_mpi(aln) == "0.8000"


# ---------------------------------------------------------------------------
# matrix / RNAz / overlap scoring
# ---------------------------------------------------------------------------


def test_get_matrix_sum(tmp_path):
    mat = tmp_path / "m"
    mat.write_text("1 2 3\n4 5 6\n7 8 9\n")
    # idx sorted -> [0, 2]; submatrix {1,3,7,9} sums to 20, divided by
    # len(idx) == 2 (the original divides by the index count, not its square)
    assert get_matrix_sum(mat, [2, 0]) == 10.0
    # missing rows/columns contribute 0 (perl undef -> numeric 0)
    assert get_matrix_sum(mat, [0, 5]) == (1.0 + 0.0 + 0.0 + 0.0) / 2


def test_get_rnaz_scores_full(monkeypatch):
    fake_stdout = (
        "Mean pairwise identity: 0.85\n"
        "Shannon entropy: 0.50\n"
        "G+C content: 0.55\n"
        "Mean single sequence MFE: -10.20\n"
        "Consensus MFE: -20.10\n"
        "Energy contribution: -5.00\n"
        "Covariance contribution: -3.30\n"
        "Combinations/Pair: 12\n"
        "Mean z-score: 4.5\n"
        "Structure conservation index: 0.77\n"
        "SVM RNA-class probability: 0.99\n"
    )

    class FakeResult:
        stdout = fake_stdout
        stderr = ""
        returncode = 0

    monkeypatch.setattr(
        "graphclust2.stages.locarna.run_cmd", lambda *a, **k: FakeResult()
    )
    scores = get_rnaz_scores("dummy.aln")
    assert scores == [
        "0.85",
        "0.50",
        "0.55",
        "-10.20",
        "-20.10",
        "-5.00",
        "-3.30",
        "12",
        "4.5",
        "0.77",
        "0.99",
    ]


def test_get_rnaz_scores_stale_carryover(monkeypatch):
    # perl keeps the previous $1 when a later chained regex fails
    fake_stdout = "Mean pairwise identity: 0.85\nShannon entropy: 0.50\n"

    class FakeResult:
        stdout = fake_stdout
        stderr = ""
        returncode = 0

    monkeypatch.setattr(
        "graphclust2.stages.locarna.run_cmd", lambda *a, **k: FakeResult()
    )
    scores = get_rnaz_scores("dummy.aln")
    assert scores[0] == "0.85" and scores[1] == "0.50"
    assert all(s == "0.50" for s in scores[2:])  # stale $1 carry-over


def test_get_rnaz_scores_garbage_raises(monkeypatch):
    class FakeResult:
        stdout = "RNAz does not understand this alignment"
        stderr = ""
        returncode = 0

    monkeypatch.setattr(
        "graphclust2.stages.locarna.run_cmd", lambda *a, **k: FakeResult()
    )
    with pytest.raises(RuntimeError, match="Unexpected RNAz output"):
        get_rnaz_scores("dummy.aln")


def test_check_node_overlap(tmp_path):
    fragmap = tmp_path / "data.map"
    fragmap.write_text(
        "1 SEQ1#1#50#+\n"
        "2 SEQ1#10#60#+\n"  # overlaps frag 1 by >= 0.1
        "3 SEQ2#1#50#+\n"
    )
    assert check_node_overlap(["1", "2"], fragmap, 0.1) == 1
    assert check_node_overlap(["1", "3"], fragmap, 0.1) == 0
    assert check_node_overlap(["1"], fragmap, 0.1) == 0


# ---------------------------------------------------------------------------
# getNodeInfo format (pins the exact bestSubtrees line layout)
# ---------------------------------------------------------------------------


def test_get_node_info_format():
    node = SubtreeNode(
        file="SUBTREES/intermediate_2_1.aln",
        names=["54", "53"],
        nleafs=2,
        sci=0.75,
        mfe="-53.79",
        mpi="0.6895",
        rnaz=["0.85", "0.5", "0.5", "-1.0", "-2.0", "-0.5", "-0.3",
              "1", "2", "0.7", "0.9"],
        len_aln=73,
        score=1.234,
        score_loc=0.987,
        size_bal=0.456,
        score_simple=0.123,
        cov_ei=1.0,
        overlap=0,
    )
    node.class_ = list(node.names)
    expected = (
        "cent MISS rank 1 score 1.234 cent 0 SVM 0 class 54:53 names 54:53"
        " sci 0.75 MPI 0.6895 REL 1:1:1:1 mfe -53.79 dens 0 BSum 0 nodeID 0"
        " nleafs 2 file 2_1.aln"
        " RNAZ 0.85:0.5:0.5:-1.0:-2.0:-0.5:-0.3:1:2:0.7:0.9"
        " LEN_MEAN 0 LEN_SD 0 LEN_ALN 73 QUAL 0.0 QUAL_ABS 0.0"
        " SC_SIMPLE 0.12 OL 0 GL 0 LOC 0.99 COV_EI 1.00 SIZE_BAL 0.46"
    )
    assert get_node_info(node, "MISS", 1) == expected


def test_perl_scalar_printing():
    from graphclust2.stages.locarna import _perl_scalar

    assert _perl_scalar(0) == "0"
    assert _perl_scalar(0.0) == "0"  # perl prints integral floats bare
    assert _perl_scalar("-53.79") == "-53.79"
    assert _perl_scalar(1) == "1"


# ---------------------------------------------------------------------------
# full-stage run with the real binaries (invariant-based)
# ---------------------------------------------------------------------------

# bestSubtrees is column-aligned by makeCol (every field padded to width+2,
# trailing padding included) -> all field gaps are \s+ and the line may end
# with padding spaces
INFO_LINE_RE = re.compile(
    r"^cent\s+MISS\s+rank\s+(?P<rank>\d+)"
    r"\s+score\s+(?P<score>-?\d+\.\d{3})"
    r"\s+cent\s+0\s+SVM\s+0"
    r"\s+class\s+(?P<class>[^\s]+)"
    r"\s+names\s+(?P<names>[^\s]+)"
    r"\s+sci\s+(?P<sci>-?\d+\.\d{2})"
    r"\s+MPI\s+(?P<mpi>\S+)"
    r"\s+REL\s+(?P<rel>[\d:]+)"
    r"\s+mfe\s+(?P<mfe>\S+)"
    r"\s+dens\s+0\s+BSum\s+0\s+nodeID\s+0\s+nleafs\s+(?P<nleafs>\d+)"
    r"\s+file\s+(?P<file>\S+)"
    r"\s+RNAZ\s+(?P<rnaz>[^\s]+)"
    r"\s+LEN_MEAN\s+0\s+LEN_SD\s+0\s+LEN_ALN\s+(?P<len_aln>\d+)"
    r"\s+QUAL\s+0\.0\s+QUAL_ABS\s+0\.0"
    r"\s+SC_SIMPLE\s+(?P<sc_simple>-?\d+\.\d{2})"
    r"\s+OL\s+(?P<ol>\d)\s+GL\s+0"
    r"\s+LOC\s+(?P<loc>-?\S+)"
    r"\s+COV_EI\s+(?P<cov_ei>\d+\.\d{2})"
    r"\s+SIZE_BAL\s+(?P<size_bal>\d+\.\d{2})\s*$"
)


@pytest.fixture(scope="module")
def stage_out(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("locarna")
    run_locarna_best_subtree(
        center_fa=TESTDATA / "1.1.center.fa",
        tree_file=TESTDATA / "1.1.tree",
        tree_matrix=TESTDATA / "1.1.matrix.tree",
        data_map=TESTDATA / "data.map",
        workdir=out,
        jobs=2,  # exercise the parallel subtree tasks
    )
    return out


def _center_seqs() -> dict[str, str]:
    seqs: dict[str, str] = {}
    rec_id = None
    for line in (TESTDATA / "1.1.center.fa").read_text().splitlines():
        if line.startswith(">"):
            rec_id = line.split()[0][1:]
            seqs[rec_id] = ""
        else:
            seqs[rec_id] += line.strip()
    return seqs


@requires_tools
def test_mlocarna_subtree_dirs(stage_out: Path):
    for sub_id, leafs in MAXIMAL_SUBTREES.items():
        sub = stage_out / "maligs.loc_new" / str(sub_id)
        assert (sub / "input").is_dir()
        assert (sub / "results" / "result.aln").exists()
        assert (sub / "results" / "result.tree").exists()
        assert (sub / "results" / "result.matrix").exists()
        # per-subset fasta: numerically sorted ids, centre-FASTA headers
        fa_ids = [
            l.split()[0][1:]
            for l in (sub / f"{sub_id}.fa").read_text().splitlines()
            if l.startswith(">")
        ]
        assert fa_ids == sorted(leafs.split(":"), key=lambda s: int(s))
        # mlocarna logs captured
        assert (stage_out / "maligs.loc_new" / "log" / f"{sub_id}.locarna_call").exists()


@requires_tools
def test_subtrees_harvest(stage_out: Path):
    subtrees_dir = stage_out / "SUBTREES"
    alns = sorted(subtrees_dir.glob("intermediate_*.aln"))
    assert alns, "no intermediates harvested"

    center = _center_seqs()
    for aln_path in alns:
        name = aln_path.name  # intermediate_{id}_{iidx}.aln
        sub_id = name.split("_")[1]

        # CLUSTALW with banner; every row's ungapped seq matches the centre
        aln, names, header = read_clustalw_alignment(aln_path.read_text())
        assert header
        assert 3 <= len(names) <= 7
        for n in names:
            assert aln[n].replace("-", "") == center[n]

        # .subtree_ids: the maximal subtree's leafs, STRING-sorted (perl quirk)
        sub_ids = (subtrees_dir / f"{aln_path.name}.subtree_ids").read_text()
        leafs = MAXIMAL_SUBTREES[int(sub_id)].split(":")
        assert sub_ids == " ".join(sorted(leafs)) + "\n"

        # .matrix copied from the mlocarna result
        mat = (subtrees_dir / f"{aln_path.name}.matrix").read_text().split()
        assert len(mat) == len(leafs) ** 2

        # .alifold: consensus line, structure line, energy remainder without
        # trailing newline; plus the RNAalifold postscript artifacts
        alifold_text = (subtrees_dir / f"{aln_path.name}.alifold").read_text()
        assert not alifold_text.endswith("\n")
        lines = alifold_text.split("\n")
        assert len(lines) == 3
        # line 0: RNAalifold consensus (gaps as "-", unaligned columns as "_")
        assert re.fullmatch(r"[ACGU\-_.]+", lines[0])
        assert len(lines[0]) == len(aln[names[0]])
        # line 1: leading run of structure characters, line 2: the energy
        # remainder " (-53.79 = -26.37 + -27.43)"
        assert re.fullmatch(r"[\(\).]+", lines[1])
        assert re.match(r"^\s+\(", lines[2])
        assert "=" in lines[2]
        assert (subtrees_dir / f"{aln_path.name}.alirna.ps").exists()
        assert (subtrees_dir / f"{aln_path.name}.ps").exists()


@requires_tools
def test_best_subtrees_ranking(stage_out: Path):
    text = (stage_out / "bestSubtrees").read_text()
    lines = text.splitlines()
    assert lines
    nodes = []
    for line in lines:
        m = INFO_LINE_RE.match(line)
        assert m, f"unparseable bestSubtrees line: {line!r}"
        nodes.append(m.groupdict())

    # ranks 1..N, SC_SIMPLE non-increasing (stable numeric-desc sort)
    assert [int(n["rank"]) for n in nodes] == list(range(1, len(nodes) + 1))
    scores = [float(n["sc_simple"]) for n in nodes]
    assert scores == sorted(scores, reverse=True)

    # every referenced intermediate file exists
    subtrees_dir = stage_out / "SUBTREES"
    for n in nodes:
        assert (subtrees_dir / f"intermediate_{n['file']}").exists()

    # winner line's names == best_subtree.aln's names
    best_aln = stage_out / "MODEL" / "best_subtree.aln"
    assert best_aln.exists()
    _, best_names, header = read_clustalw_alignment(best_aln.read_text())
    assert header
    winner = set(nodes[0]["names"].split(":"))
    assert set(best_names) == winner
    assert winner <= set(MAXIMAL_SUBTREES[int(nodes[0]["file"].split("_")[0])].split(":"))


@requires_tools
def test_model_outputs(stage_out: Path):
    model = stage_out / "MODEL"
    assert (stage_out / "Tree").is_dir()  # mkdir Tree (unused by the original)

    best_aln = model / "best_subtree.aln"
    assert best_aln.exists()
    assert (model / "best_subtree.aln.ps").exists()

    # byte-identical to the winning SUBTREES intermediate (plain cp)
    best_text = best_aln.read_text()
    candidates = [
        p.read_text() for p in (stage_out / "SUBTREES").glob("intermediate_*.aln")
    ]
    assert best_text in candidates

    # model.tree.fa: winner's names, numerically sorted, centre headers
    tree_fa = (model / "model.tree.fa").read_text().splitlines()
    ids = [l.split()[0][1:] for l in tree_fa if l.startswith(">")]
    _, best_names, _ = read_clustalw_alignment(best_text)
    assert ids == sorted(best_names, key=lambda s: int(s))

    # model realignment ran (center_model_type=5, tree_aligs!=2)
    assert (model / "results" / "result.aln").exists()
    assert (model / "results" / "result.tree").exists()
    assert (model / "locarna.out").exists()


@requires_tools
def test_rerun_is_resumable(stage_out: Path):
    # second run: mlocarna skips existing result.aln, outputs stay consistent
    before = (stage_out / "MODEL" / "best_subtree.aln").read_text()
    result = run_locarna_best_subtree(
        center_fa=TESTDATA / "1.1.center.fa",
        tree_file=TESTDATA / "1.1.tree",
        tree_matrix=TESTDATA / "1.1.matrix.tree",
        data_map=TESTDATA / "data.map",
        workdir=stage_out,
        jobs=1,
    )
    assert result is not None
    assert result.read_text() == before

def test_locarna_best_subtree_resume_skip(tmp_path):
    """Complete MODEL outputs (best_subtree.aln + results/result.aln)
    short-circuit the whole LocARNA stage — no binaries needed."""
    wd = tmp_path / "LOCARNA" / "1.1"
    model_dir = wd / "MODEL"
    (model_dir / "results").mkdir(parents=True)
    best = model_dir / "best_subtree.aln"
    best.write_text(">1\nACGU\n//\n")
    (model_dir / "results" / "result.aln").write_text(">1\nACGU\n//\n")

    center_fa = tmp_path / "center.fa"
    center_fa.write_text(">1\nACGU\n")
    tree = tmp_path / "tree"
    tree.write_text("((1:1,2:1)int:1,3:1)root;\n")
    matrix = tmp_path / "matrix.tree"
    matrix.write_text("1 0.0\n0.0 1\n")
    data_map = tmp_path / "data.map"
    data_map.write_text("1 1#1#4#+\n")

    res = run_locarna_best_subtree(
        center_fa, tree, matrix, data_map, wd
    )
    assert res == best
    # the stage must not have created any subtree-alignment work
    assert not (wd / "maligs.loc_new").exists()
    assert not (wd / "SUBTREES").exists()


def test_get_matrix_sum_empty_idx(tmp_path):
    """Empty index list returns 0.0 instead of dividing by zero (stale-state
    safety net in node_score)."""
    mat = tmp_path / "m"
    mat.write_text("1 0.5\n0.5 1\n")
    assert get_matrix_sum(mat, []) == 0.0
