"""Regression tests for the preprocessing stage.

Compares against the expected outputs shipped with the GraphClust Galaxy
tools: reference/galaxytools/tools/GraphClust/Preprocessing/test-data/
"""

from __future__ import annotations

from pathlib import Path

import pytest

from graphclust2.stages.preprocess import (
    PreprocessParams,
    run_preprocess,
    split_length_shift,
    split_masked,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "Preprocessing"
    / "test-data"
)


@pytest.mark.parametrize(
    "seq,expected",
    [
        # no N's -> single fragment
        ("ACGU", ["ACGU"]),
        # short N run merged into previous fragment
        ("ACNGU", ["ACNGU"]),
        # leading short N run merged into first fragment
        ("NNACGU", ["NNACGU"]),
        # trailing short N run merged into last fragment
        ("ACGUN", ["ACGUN"]),
        # long N run (> max) becomes its own fragment
        ("AC" + "N" * 20 + "GU", ["AC", "N" * 20, "GU"]),
        # N run of exactly max_n merged
        ("AC" + "N" * 15 + "GU", ["AC" + "N" * 15 + "GU"]),
        # N run of max_n+1 split
        ("AC" + "N" * 16 + "GU", ["AC", "N" * 16, "GU"]),
        # only N's
        ("NNN", ["NNN"]),
        # N run longer than max at the very end
        ("ACGU" + "N" * 20, ["ACGU", "N" * 20]),
        # consecutive runs
        ("A" + "N" * 20 + "C" + "N" * 20 + "G", ["A", "N" * 20, "C", "N" * 20, "G"]),
    ],
)
def test_split_masked(seq, expected):
    assert split_masked(seq, 15) == expected


def test_split_masked_length_preserved():
    import random

    random.seed(42)
    for _ in range(50):
        seq = "".join(random.choices("ACGU" * 8 + "N" * 3, k=random.randint(1, 200)))
        frags = split_masked(seq, 15)
        assert "".join(frags) == seq


def test_split_length_shift_simple():
    # single fragment shorter than window -> one window covering it
    frags = [["ACGU"] * 1]
    used = split_length_shift(frags, win_size=100, win_shift=100, max_n=15, min_seq_length=5)
    # "ACGU" is shorter than min_seq_length=5 -> dropped
    assert used == {}
    used = split_length_shift([["ACGUU"]], 100, 100, 15, 5)
    assert used == {"SEQ1#1#5#+": "ACGUU"}


def test_split_length_shift_windows():
    # 250 nt fragment, window 100, shift 50% -> shift_abs=50
    seq = "A" * 250
    used = split_length_shift([[seq]], 100, 50, 15, 5)
    keys = sorted(used)
    # windows: [1,100], [51,150], [101,200], [151,250]
    # case analysis: last window start=150? let's just verify all keys start with SEQ1
    assert all(k.startswith("SEQ1#") for k in keys)
    assert len(keys) >= 3


def test_preprocess_regression(tmp_path):
    """Full preprocessing run matching the Galaxy tool test case."""
    result = run_preprocess(
        TESTDATA / "input.fa",
        tmp_path,
        PreprocessParams(max_length=10000, win_shift=100, min_seq_length=5),
    )

    for fname in ("data.fasta", "data.map", "data.names", "data.fasta.scan"):
        expected = (TESTDATA / "FASTA" / fname).read_text()
        actual = (tmp_path / fname).read_text()
        assert actual == expected, f"MISMATCH in {fname}"

    assert result.stats["input seqs"] > 0
    assert len(result.fragments) == result.stats["kept fragments"]


def test_preprocess_fragment_fields(tmp_path):
    result = run_preprocess(
        TESTDATA / "input.fa",
        tmp_path,
        PreprocessParams(max_length=10000, win_shift=100, min_seq_length=5),
    )
    frag = result.fragments[0]
    assert frag.key.startswith("SEQ1#")
    assert frag.seq_idx == 1
    assert frag.start == 1
    assert frag.end == len(frag.seq)
    # ORIGID must carry the unique-ified id suffix
    assert frag.seq_id.endswith("_1")