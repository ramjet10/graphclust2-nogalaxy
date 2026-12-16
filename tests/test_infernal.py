"""Tests for the Infernal stage (cmbuild / cmcalibrate / cmsearch).

The GraphClust-2 workflow ships no golden CMs (the production CMs were built
on Galaxy datasets we cannot reproduce byte-exactly across machines), so
these tests assert the *invariants* the stage and its downstream consumers
rely on, plus the probe-verified behaviours:

* the CM is named after the alignment file (``model.cmfinder.stk`` ->
  ``model.cmfinder``), like production (no ``-n``);
* the p7 filter flags (workflow ``controlling_filter_p7_hmm`` values) are
  byte-no-ops for the CM model data (COM history lines excluded);
* seeded cmcalibrate is deterministic (same seed -> same model bytes);
* cmsearch refuses an uncalibrated CM (rc=1) — calibration is mandatory;
* the ``--tblout`` body parses under the fixed indices ``glob_res.pl`` uses
  (SEQID 0, START 7, STOP 8, STRAND 9, BITSCORE 14, EVALUE 15), top strand
  only, and true RF00005 members clear the collection thresholds
  (bitscore >= 20, E-value < 0.001);
* zero hits exit 0; the stage resume marker short-circuits reruns;
* ``calibrate=False`` skips cmsearch with a header-only tblout.

The slow pieces (one full build+calibrate+search chain, shared module-wide;
the calibration-determinism pair) use the CMFinder test-data alignment
(RF00005, 66 sequences) and run with an explicit ``--cpu`` to keep the suite
fast — probe-verified: the thread count does not change the calibrated model
bytes or the cmsearch hit set.  Tests needing the Infernal binaries are
skipped otherwise.
"""

from __future__ import annotations

import random
import shutil
from pathlib import Path

import pytest

from graphclust2.stages.infernal import (
    InfernalParams,
    cm_name_from_stk,
    parse_tblout_hits,
    run_cmbuild,
    run_cmsearch,
    run_infernal,
)
from graphclust2.utils import run_cmd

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
FRAG_FA = TESTDATA / "cmfinder.fa"

HAS_INFERnal = all(
    shutil.which(b) is not None for b in ("cmbuild", "cmcalibrate", "cmsearch")
)
requires_infernal = pytest.mark.skipif(
    not HAS_INFERnal, reason="cmbuild/cmcalibrate/cmsearch binaries not available"
)


def _strip_meta(b: bytes) -> bytes:
    """CM content without the embedded metadata lines: COM (command history,
    records the exact command line incl. absolute paths) and DATE (build/
    calibration timestamp).  The model bytes themselves are deterministic —
    probe-verified — so two runs differ only in these lines."""
    return b"".join(
        line for line in b.splitlines(keepends=True)
        if not line.startswith(b"COM") and not line.startswith(b"DATE")
    )


@pytest.fixture(scope="module")
def full_result(tmp_path_factory):
    """One full build -> calibrate -> search chain on the RF00005 test data,
    shared by all downstream assertions (calibration is the slow part)."""
    outdir = tmp_path_factory.mktemp("infernal_e2e")
    return run_infernal(STK, FRAG_FA, outdir, InfernalParams(calibrate_cpu=16))


# ---------------------------------------------------------------- unit tests

def test_cm_name_from_stk():
    assert cm_name_from_stk("model.cmfinder.stk") == "model.cmfinder"
    assert cm_name_from_stk(Path("/x/y/1.2.tree.stk")) == "1.2.tree"
    assert cm_name_from_stk("plain") == "plain"


@requires_infernal
def test_cmbuild_creates_cm_and_summary(tmp_path):
    cm, summary = run_cmbuild(STK, tmp_path)
    assert cm.name == "model.cmfinder.cm"
    text = cm.read_text()
    assert text.startswith("INFERNAL1/a [")
    assert "NAME     model.cmfinder" in text  # named after the alignment file
    s = summary.read_text()
    assert "cmbuild :: covariance model construction" in s
    assert "model.cmfinder.stk" in s


@requires_infernal
def test_p7_filter_flags_are_byte_noops(tmp_path):
    """The workflow's controlling_filter_p7_hmm values (p7ere 0.38,
    EmN/EvN/ElfN/EgfN 200) change nothing in the CM model data — only the
    embedded COM history lines differ."""
    bare = tmp_path / "bare.cm"
    run_cmd(
        ["cmbuild", "--fast", "--symfrac", "0.5", "--wpb", "--enone",
         "-F", str(bare), str(STK)],
        capture=True,
    )
    cm, _ = run_cmbuild(STK, tmp_path, InfernalParams())
    assert _strip_meta(cm.read_bytes()) == _strip_meta(bare.read_bytes())


@requires_infernal
def test_search_requires_calibration(tmp_path):
    """cmsearch aborts (rc=1) on an uncalibrated CM — probe-verified with
    and without -T/--nohmm; hence calibration is mandatory."""
    cm, _ = run_cmbuild(STK, tmp_path)
    with pytest.raises(RuntimeError) as excinfo:
        run_cmsearch(cm, FRAG_FA, tmp_path)
    assert "cmcalibrate" in str(excinfo.value)


@requires_infernal
def test_no_calibrate_skips_search(tmp_path):
    res = run_infernal(STK, FRAG_FA, tmp_path, InfernalParams(calibrate=False))
    assert res.calibrated is False
    assert res.n_hits == 0
    assert res.calibrate_summary is None
    assert res.cm.exists()  # CM still built
    text = res.tblout.read_text()
    assert text.startswith("#")
    assert parse_tblout_hits(res.tblout) == []
    # no done-marker: a later calibrated rerun must not be short-circuited
    assert not (tmp_path / "model.cmfinder.infernal.done").exists()


@requires_infernal
def test_zero_hits_exit_zero(tmp_path):
    """A calibrated CM against unrelated sequences: rc=0, zero hits
    (probe-verified) — the pipeline must not treat that as a failure."""
    random.seed(7)
    junk = tmp_path / "junk.fa"
    junk.write_text(
        "".join(
            f">JUNK{i}\n{''.join(random.choice('ACGU') for _ in range(200))}\n"
            for i in range(20)
        )
    )
    params = InfernalParams(calibrate_l=0.05, calibrate_cpu=8)
    res = run_infernal(STK, junk, tmp_path / "junkrun", params)
    assert res.n_hits == 0
    assert res.tblout.exists()
    assert parse_tblout_hits(res.tblout) == []


# ------------------------------------------------- end-to-end (shared CM)

@requires_infernal
def test_end_to_end_artifacts(full_result):
    res = full_result
    assert res.model_name == "model.cmfinder"
    assert res.cm.exists() and res.build_summary.exists()
    assert res.tblout.exists() and res.search_stdout.exists()
    assert res.calibrate_summary is not None and res.calibrate_summary.exists()
    assert res.calibrated is True
    assert (res.outdir / "model.cmfinder.infernal.done").exists()
    # probe-verified hit count for this CM/seqdb pair
    assert res.n_hits == 16
    out = res.search_stdout.read_text()
    assert "Hit scores" in out
    assert "model.cmfinder" in out


@requires_infernal
def test_tblout_column_contract(full_result):
    """glob_res.pl reads SEQID=$line[0], START=$line[7], STOP=$line[8],
    BITSCORE=$line[14], EVALUE=$line[15] after split(' '); the stage's tblout
    must parse under those indices (Infernal 1.1.5 layout)."""
    hits = parse_tblout_hits(full_result.tblout)
    assert len(hits) == 16
    for h in hits:
        assert h["SEQID"].isdigit()  # cmfinder.fa headers are numeric ids
        assert h["STRAND"] == "+"  # --toponly
        start, stop = int(h["START"]), int(h["STOP"])
        assert 1 <= start <= stop
        assert h["raw"][6] == "73"  # mdl to == CLEN of the RF00005 CM
        # true RF00005 members clear the collection thresholds
        assert float(h["BITSCORE"]) >= 20.0  # cm_min_bitscore
        assert float(h["EVALUE"]) < 0.001  # cm_max_eval


@requires_infernal
def test_resume_skips_completed_stage(full_result):
    res = full_result
    before = res.tblout.stat().st_mtime_ns
    again = run_infernal(STK, FRAG_FA, res.outdir, InfernalParams())
    assert again.tblout == res.tblout
    assert again.n_hits == res.n_hits
    assert res.tblout.stat().st_mtime_ns == before  # nothing re-run


# ---------------------------------------------- calibration determinism pair

@requires_infernal
def test_calibration_deterministic_same_seed(tmp_path):
    """Two independent build+calibrate runs with the same seed produce
    identical CM model bytes (COM history lines excluded).  Low L keeps this
    fast; the module-wide chain above uses the production L=0.5."""
    params = InfernalParams(calibrate_l=0.05, calibrate_cpu=8)
    c1 = tmp_path / "a"
    c2 = tmp_path / "b"
    run_infernal(STK, FRAG_FA, c1, params)
    run_infernal(STK, FRAG_FA, c2, params)
    cm1 = (c1 / "model.cmfinder.cm").read_bytes()
    cm2 = (c2 / "model.cmfinder.cm").read_bytes()
    # COM/DATE metadata lines embed absolute paths and timestamps -> the
    # files differ ...
    assert cm1 != cm2
    # ... but the model bytes must not
    assert _strip_meta(cm1) == _strip_meta(cm2)