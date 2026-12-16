"""Regression tests for the gSpan encoding stage (RNAfold flavor).

Compares byte-exactly against the expected output shipped with the GraphClust
Galaxy tools:
  reference/galaxytools/tools/GraphClust/Structure_GSPAN/test-data/
    sample_3.struct  ->  GSPAN_Outputs/sample_3.1.group.gspan.bz2
"""

from __future__ import annotations

import bz2
from pathlib import Path

import pytest

from graphclust2.stages.gspan import (
    GSpanParams,
    get_backbone_graph,
    get_struct_graph,
    read_vrna_fasta,
    run_gspan_fold,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "Structure_GSPAN"
    / "test-data"
)


def _read_bz2(path: Path) -> list[str]:
    with bz2.open(path, "rt") as fh:
        return fh.read().split("\n")


def test_read_vrna_fasta():
    records = read_vrna_fasta(TESTDATA / "sample_3.struct", "MFE")
    assert len(records) == 3
    assert records[0].seq_id == "SECIS_1"
    assert records[0].length == 63
    assert records[0].struct_mfe.startswith("...............(((((.")
    # energy must be stripped from the structure
    assert "(" in records[0].struct_mfe
    assert "-14.20" not in records[0].struct_mfe
    assert records[0].seq == "AUUUUAUCCAUGAAAGUGUUUCCUCUAAACCUAUGUGGAGGAACACCUGAUGUCCAGGAAAAU"


def test_get_backbone_graph_simple():
    lines = get_backbone_graph("ACGU", 0, 1, 0, 3)
    assert lines == [
        "v 0 A 1",
        "v 1 C 2",
        "v 2 G 3",
        "v 3 U 4",
        "e 0 1 > 1",
        "e 1 2 > 1",
        "e 2 3 > 1",
    ]


def test_get_struct_graph_pair_order_and_stack():
    # (((...))) : closing order is inner->outer, all three pairs stack
    struct = "(((...)))"
    lines, new_gi = get_struct_graph(struct, 0, 9, stacks=True)
    # pair edges in closing-bracket order, gi offset by curr_gi=0
    pair_edges = [l for l in lines if l.endswith(" s ") or l.endswith(" s")]
    assert pair_edges == [
        "e 2 6 s ",
        "e 1 7 s ",
        "e 0 8 s ",
    ]
    # stack vertices start at gi = win_size = 9
    assert "v 9 P" in lines
    assert "v 10 P" in lines
    assert new_gi == 11


def test_get_struct_graph_no_stack():
    struct = "(((...)))"
    lines, new_gi = get_struct_graph(struct, 0, 9, stacks=False)
    assert not any(l.endswith(" P") for l in lines)
    assert new_gi == 9


def test_gspan_regression(tmp_path):
    """Full RNAfold-flavor gSpan run matching the Galaxy tool test case."""
    out = run_gspan_fold(
        TESTDATA / "sample_3.struct",
        tmp_path,
        GSpanParams(
            input_format="vrna-simple",
            structure_type="MFE",
            stacks=True,
            seq_graph_t=True,
            group_size=10000,
        ),
    )
    assert len(out) == 1
    actual = _read_bz2(out[0])
    expected = _read_bz2(
        TESTDATA / "GSPAN_Outputs" / "sample_3.1.group.gspan.bz2"
    )
    # both end with a trailing empty string from the final newline
    assert len(actual) == len(expected), (
        f"line count mismatch: got {len(actual)}, expected {len(expected)}"
    )
    mismatches = []
    for i, (a, e) in enumerate(zip(actual, expected)):
        if a != e:
            mismatches.append((i, a, e))
            if len(mismatches) >= 5:
                break
    assert not mismatches, f"first mismatches: {mismatches}"


def test_gspan_grouping(tmp_path):
    """With group_size=1 we get one file per sequence."""
    out = run_gspan_fold(
        TESTDATA / "sample_3.struct",
        tmp_path,
        GSpanParams(group_size=1),
    )
    assert len(out) == 3
    # each file should contain exactly one t/u/s header triple
    for f in out:
        lines = _read_bz2(f)
        assert sum(1 for l in lines if l.startswith("t #")) == 1
        assert sum(1 for l in lines if l.startswith("u #")) == 1
        assert sum(1 for l in lines if l.startswith("s #")) == 1

def test_gspan_fold_resume_skip(tmp_path):
    """Pre-existing group files short-circuit the encoding."""
    sentinel = tmp_path / "1.group.gspan"
    sentinel.write_bytes(b"SENTINEL")
    out = run_gspan_fold(
        TESTDATA / "sample_3.struct",
        tmp_path,
        GSpanParams(group_size=10000),
    )
    assert out == [sentinel]
    assert sentinel.read_bytes() == b"SENTINEL"
