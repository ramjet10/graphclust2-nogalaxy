"""Regression tests for the gSpan encoding stage (RNAshapes flavor).

Compares byte-exactly against the expected output shipped with the GraphClust
Galaxy tools (generated with rnashapes 2.1.6 and the wrapper defaults):
  reference/galaxytools/tools/GraphClust/GSPAN/test-data/
    data.fasta  ->  GSPAN_Outputs/1.group.gspan.bz2
"""

from __future__ import annotations

import bz2
from pathlib import Path

from graphclust2.stages.gspan_rnashapes import (
    RnaShapesGSpanParams,
    parse_shape_levels,
    run_gspan_rnashapes,
    select_shape_level,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "GSPAN"
    / "test-data"
)


def _read_bz2(path: Path) -> list[str]:
    with bz2.open(path, "rt") as fh:
        return fh.read().split("\n")


def test_parse_shape_levels_plain():
    level_lens, change = parse_shape_levels("3")
    assert change is False
    assert level_lens == [-1] * 5


def test_parse_shape_levels_two_levels():
    level_lens, change = parse_shape_levels("3=0,5=80")
    assert change is True
    # index = level - 1
    assert level_lens == [-1, -1, 0, -1, 80]


def test_parse_shape_levels_invalid():
    import pytest

    with pytest.raises(ValueError):
        parse_shape_levels("3=100,5=200")  # first level must start at 0
    with pytest.raises(ValueError):
        parse_shape_levels("6=0")  # only levels 1-5


def test_select_shape_level():
    level_lens, change = parse_shape_levels("3=0,5=80")
    assert select_shape_level(level_lens, change, 40, 3) == 3
    assert select_shape_level(level_lens, change, 150, 3) == 5
    assert select_shape_level(level_lens, change, 80, 3) == 5
    assert select_shape_level(level_lens, change, 79, 3) == 3
    # plain level: always the default
    assert select_shape_level([-1] * 5, False, 40, 3) == 3


def test_gspan_rnashapes_regression(tmp_path):
    """Full RNAshapes-flavor gSpan run matching the Galaxy tool test case.

    Wrapper params (fasta2shrep_gspan.xml test):
      -stack, -M 5, -c 20, -win 40,150, -shift 30, -u, -seq-graph-t,
      -group 10000, -t '3=0,5=80'   (no -abstr, no -cue)
    """
    params = RnaShapesGSpanParams(
        windows=[40, 150],
        shift_percent=30,
        shape_levels="3=0,5=80",
        max_shreps=5,
        rel_energy=20,
        ignore_unstable=True,
        seq_graph_t=True,
        stacks=True,
        group_size=10000,
    )
    out = run_gspan_rnashapes(TESTDATA / "data.fasta", tmp_path, params)
    assert len(out) == 1
    actual = _read_bz2(out[0])
    expected = _read_bz2(TESTDATA / "GSPAN_Outputs" / "1.group.gspan.bz2")
    assert len(actual) == len(expected), (
        f"line count mismatch: got {len(actual)}, expected {len(expected)}"
    )
    mismatches = []
    for i, (a, e) in enumerate(zip(actual, expected)):
        if a != e:
            mismatches.append((i, a[:120], e[:120]))
            if len(mismatches) >= 5:
                break
    assert not mismatches, f"first mismatches: {mismatches}"


def test_gspan_rnashapes_header_structure(tmp_path):
    """Sanity-check the emitted header lines for the first sequence."""
    params = RnaShapesGSpanParams(
        windows=[40, 150],
        shift_percent=30,
        shape_levels="3=0,5=80",
        max_shreps=5,
        rel_energy=20,
        ignore_unstable=True,
        seq_graph_t=True,
        stacks=True,
        group_size=10000,
    )
    out = run_gspan_rnashapes(TESTDATA / "data.fasta", tmp_path, params)
    lines = _read_bz2(out[0])
    # t header for sequence 1 (120 nt fragment of RF00001_rep.0)
    t_line = next(l for l in lines if l.startswith("t #"))
    assert t_line.startswith("t # SEQID 1 ")
    assert "SEQLEN 120 " in t_line
    assert "MAXWINSHREPS 5 " in t_line
    assert "RNASHAPES -w 40,150 " in t_line
    assert "-SHIFT%w 30 " in t_line
    assert "-c 20 " in t_line
    assert "-t 3=0,5=80 " in t_line
    assert "-u 1 " in t_line
    # first component after the t header is the whole-sequence u graph
    u_idx = next(i for i, l in enumerate(lines) if l.startswith("u #"))
    assert lines[u_idx].startswith("u # SEQID 1 ")
    assert "ENERGY 0.00 SHAPE _ STRUCT " in lines[u_idx]
    # window header for the first 40-nt window
    w_idx = next(i for i, l in enumerate(lines) if l.startswith("w #"))
    assert "SHAPE_TYPE 3 " in lines[w_idx]
    assert "GLOBALFOLD 0 " in lines[w_idx]
    assert "WSIZE 40 " in lines[w_idx]
    assert "WSTART 1 " in lines[w_idx]
    assert "WEND 40 " in lines[w_idx]
    assert "WCENT 21.5 " in lines[w_idx]
    assert "WSAMPLE 0 " in lines[w_idx]
    # first shrep component after the window header
    s_idx = w_idx + 1
    assert lines[s_idx].startswith("s # SEQID 1 ")
    assert "ENERGY " in lines[s_idx]
    assert "SHAPE " in lines[s_idx]
    assert "STRUCT " in lines[s_idx]
    assert "SEQ " in lines[s_idx]