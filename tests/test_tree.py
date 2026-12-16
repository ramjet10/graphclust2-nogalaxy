"""Regression tests for the WPGMA tree stage (pgma + rnaclustScores2Dist port).

Byte-exact regression against the GraphClust Galaxy test data:

  reference/galaxytools/tools/GraphClust/LocARNAGraphClust/test-data/
    1.1.matrix.tree  (20x20 kNN similarity matrix)
    1.1.tree         (expected newick output of matrix2tree)

The names file of the original pipeline is the numeric sort of the cluster's
kNN fragment ids (``newpreMlocarna.pl``: ``sort { $a <=> $b }``), verified
against the matrix rows (row 0 = fragment 7's similarities).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from graphclust2.stages.tree import (
    matrix_to_tree,
    perl_num,
    pgma,
    scores_to_dist,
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

# kNN fragment ids of cluster 1 (names file = numeric sort of center.ids)
CLUSTER1_NAMES = [
    "7", "9", "10", "15", "16", "17", "18", "23", "28", "30",
    "31", "32", "33", "35", "37", "46", "51", "52", "53", "54",
]


def test_perl_num():
    assert perl_num(0) == "0"
    assert perl_num(2.0) == "2"
    assert perl_num(0.426717) == "0.426717"
    assert perl_num(1 / 3) == "0.333333333333333"
    assert perl_num(0.1 + 0.2) == "0.3"
    assert perl_num(float("inf")) == "inf"
    assert perl_num(float("-inf")) == "-inf"


def test_cpp_num():
    # C++ cout default: %g with precision 6
    from graphclust2.stages.tree import cpp_num

    assert cpp_num(0.133216) == "0.133216"
    assert cpp_num(0.0) == "0"
    assert cpp_num(0.0172647) == "0.0172647"
    assert cpp_num(0.19444) == "0.19444"
    assert cpp_num(1e-5) == "1e-05"


def test_scores_to_dist_basic():
    text = "1 2 0.5\n2 3 0.8\n1 3 inf\n"
    out = scores_to_dist(text, quantile=1.0)
    # m = max(0.5, 0.8) = 0.8; dist = max(m - s, 0); inf lines pass through
    assert out == "1 2 0.3\n2 3 0\n1 3 inf\n"


def test_scores_to_dist_quantile():
    # 10 scores 0.1 .. 1.0; quantile 0.9993 -> index int(0.9993 * 9) = 8
    text = "".join(f"1 {i + 2} {(i + 1) / 10:.1f}\n" for i in range(10))
    out = scores_to_dist(text, quantile=0.9993)
    # m = 0.9 -> first score 0.1 -> dist 0.8 ; top score 1.0 -> dist 0
    lines = out.splitlines()
    assert lines[0] == "1 2 0.8"
    assert lines[-1] == "1 11 0"


def test_scores_to_dist_negative_clamped():
    text = "1 2 0.9\n2 3 0.2\n"
    out = scores_to_dist(text, quantile=1.0)
    # m = 0.9; 0.9 - 0.9 = 0 -> "0" ; 0.9 - 0.2 = 0.7
    assert out == "1 2 0\n2 3 0.7\n"


def test_pgma_simple():
    # three leaves; min pair (b, a) merges first; larger index becomes the
    # left child (port of cluster[min_i] = Node(cluster[min_i], cluster[min_j]))
    names = ["a", "b", "c"]
    triples = [(2, 1, "0.2"), (3, 1, "0.4"), (3, 2, "0.6")]
    tree = pgma(names, triples)
    # merge a,b at height 0.1; d(ab, c) = (0.4 + 0.6)/2 = 0.5;
    # merge at height 0.25 -> c:0.25, (a,b):0.15, root:0
    assert tree == "(c:0.25,(b:0.1,a:0.1):0.15):0\n"


def test_pgma_single_leaf():
    assert pgma(["only"], []) == "only:0\n"


def test_pgma_empty():
    assert pgma([], []) == "()\n"


def test_pgma_rejects_upper_triangle():
    with pytest.raises(ValueError):
        pgma(["a", "b"], [(1, 2, "0.5")])  # j > i


def test_matrix_to_tree_regression():
    """Byte-exact reproduction of the reference cluster-1 tree."""
    matrix_text = (TESTDATA / "1.1.matrix.tree").read_text()
    tree = matrix_to_tree(matrix_text, CLUSTER1_NAMES)
    expected = (TESTDATA / "1.1.tree").read_text()
    assert tree == expected, (
        "first difference: "
        + next(
            (
                f"pos {i}: got {a!r} expected {e!r}"
                for i, (a, e) in enumerate(zip(tree, expected))
                if a != e
            ),
            "length mismatch",
        )
    )


def test_matrix_to_tree_regression_identical_expected():
    """The LocARNA test-data tree equals the PrepareForMlocarna one."""
    a = (TESTDATA / "1.1.tree").read_text()
    b = (
        Path(__file__).resolve().parents[1]
        / "reference"
        / "galaxytools"
        / "tools"
        / "GraphClust"
        / "PrepareForMlocarna"
        / "test-data"
        / "CLUSTER"
        / "1.1.tree"
    ).read_text()
    assert a == b