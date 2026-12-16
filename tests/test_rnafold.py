"""Tests for the RNAfold MFE structure-prediction stage.

Unit tier (no binary): the flag mapping from :class:`RNAfoldParams` to the
RNAfold command line.  Integration tier (requires the ``RNAfold`` binary):
folding a small FASTA, the output being parseable by the gSpan stage's
``read_vrna_fasta``, and the resume/force behaviour.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from graphclust2.stages.gspan import read_vrna_fasta
from graphclust2.stages.rnafold import (
    RNAfoldParams,
    build_rnafold_cmd,
    run_rnafold,
)

HAS_RNAFOLD = shutil.which("RNAfold") is not None
requires_rnafold = pytest.mark.skipif(
    not HAS_RNAFOLD, reason="RNAfold binary not available"
)

# three short hairpin-ish sequences (the first two are the RF00001 5S
# representatives shipped with the GraphClust-2 cliques dataset)
SMALL_FA = (
    ">seq1 RF00001\n"
    "GUCUAUGGCCAUACCACCCUGAAUGUGCUUGAUCUCAUCUGAUCUCGUGAAGCCAAGCAGGGUGGGGCC"
    "UAGUUAGUACUUGGAUGGGAGACUUCCUGGGAAUAUAAGCUGCUGUUGGCU\n"
    ">seq2 RF00001\n"
    "CUUUACGGCCACACCACCCUGAACGCACCGGAUCUCGACUGACCUUGAAAGCUAAGCAGGAUCGGG"
    "CCUGGUUAGUAUUGGGAUGGCAGACCCCCUGGAAAUACAGGGUGCUGAAGGU\n"
    ">seq3 RF00001\n"
    "GGGAAAUCCUGUAGUACACCCUGAACUCACCGGAUCUCGACUGACCUUGAAAGCUAAGCAGGAUCGGG\n"
)


# ---------------------------------------------------------------------------
# unit tier — flag plumbing
# ---------------------------------------------------------------------------


def test_default_cmd_matches_workflow_tool_state():
    """The default flags are the workflow's RNAfold tool_state values."""
    cmd = build_rnafold_cmd(RNAfoldParams())
    assert cmd[0] == "RNAfold"
    for flag in ("--noLP", "--noconv", "--noGU", "--noClosingGU",
                 "--noTetra", "--noPS"):
        assert flag in cmd
    assert cmd[cmd.index("-T") + 1] == "37.0"
    assert cmd[cmd.index("-d") + 1] == "2"
    # --noDP requires -p (partition function), which pf=false disables
    assert "--noDP" not in cmd


def test_flags_toggle_off():
    p = RNAfoldParams(no_gu=False, no_closing_gu=False, no_lp=False,
                      no_tetra=False, noconv=False, no_ps=False)
    cmd = build_rnafold_cmd(p)
    for flag in ("--noGU", "--noClosingGU", "--noLP", "--noTetra",
                 "--noconv", "--noPS"):
        assert flag not in cmd


def test_threads_flag():
    # serial (default): no batching flag at all
    assert not any(c.startswith("--jobs") for c in build_rnafold_cmd(
        RNAfoldParams()))
    # threads > 1: the long '--jobs=N' form (the short '-j' takes no value)
    cmd = build_rnafold_cmd(RNAfoldParams(threads=4))
    assert "--jobs=4" in cmd


# ---------------------------------------------------------------------------
# integration tier
# ---------------------------------------------------------------------------


@pytest.fixture()
def small_fasta(tmp_path):
    fa = tmp_path / "small.fa"
    fa.write_text(SMALL_FA)
    return fa


@requires_rnafold
def test_fold_output_parses_as_vrna_simple(small_fasta, tmp_path):
    out = run_rnafold(small_fasta, tmp_path / "fold.out")
    assert out.exists() and out.stat().st_size > 0
    records = read_vrna_fasta(out, "MFE")
    assert len(records) == 3
    assert [r.header for r in records] == ["seq1 RF00001", "seq2 RF00001",
                                           "seq3 RF00001"]
    for rec in records:
        assert rec.struct_mfe
        assert len(rec.struct_mfe) == len(rec.seq)
        assert set(rec.struct_mfe) <= set(".()")


@requires_rnafold
def test_resume_skips_and_force_redoes(small_fasta, tmp_path, monkeypatch):
    import graphclust2.stages.rnafold as mod

    out = tmp_path / "fold.out"
    run_rnafold(small_fasta, out)
    mtime = out.stat().st_mtime_ns

    calls = []
    real_run = mod.subprocess.run

    def counting_run(*args, **kwargs):
        calls.append(args)
        return real_run(*args, **kwargs)

    monkeypatch.setattr(mod.subprocess, "run", counting_run)
    run_rnafold(small_fasta, out)  # resume: no new subprocess
    assert calls == []
    assert out.stat().st_mtime_ns == mtime

    run_rnafold(small_fasta, out, force=True)  # force: one new subprocess
    assert len(calls) == 1


@requires_rnafold
def test_empty_input_raises(tmp_path):
    fa = tmp_path / "empty.fa"
    fa.write_text("")
    with pytest.raises(RuntimeError, match="empty"):
        run_rnafold(fa, tmp_path / "fold.out")


@requires_rnafold
def test_missing_input_raises(tmp_path):
    with pytest.raises(Exception):
        run_rnafold(tmp_path / "nope.fa", tmp_path / "fold.out")