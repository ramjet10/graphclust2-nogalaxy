"""Regression tests for the cmfinder consensus-refinement stage.

The GraphClust Galaxy tool ships a byte-exact test case (``in.model.tree.stk``
+ ``cmfinder.fa`` + ``--g 1.0`` -> ``model.cmfinder.stk``, produced with
cmfinder 0.2), and cmfinder 0.2 is deterministic and independent of the input
row order (probe-verified), so the end-to-end test compares the stage output
byte-for-byte against that golden.

The intermediate artifacts (alifold.pl's ``.alifold`` and mloc2stockholm's
``.sth``) are not part of the original test data; probe-verified goldens from
the real perl wrappers (RNAalifold 2.6.4) live in ``tests/fixtures/cmfinder/``:

* ``model_tree.stk.alifold.golden`` — RNAalifold stdout split into the three
  ``.alifold`` lines for ``in.model.tree.stk``;
* ``model.tree.stk.perl`` — the real mloc2stockholm.pl output.  Its row order
  is perl-hash order (nondeterministic across runs), so it is compared
  order-normalised; the port emits CLUSTALW first-appearance order.

End-to-end tests need the ``cmfinder`` (0.2) and ``RNAalifold`` binaries and
are skipped otherwise.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from graphclust2.stages.cmfinder import (
    SS_CONS_LABEL,
    clustal_to_stockholm,
    run_cmfinder,
    write_alifold_consensus,
)

TESTDATA = (
    Path(__file__).resolve().parents[1]
    / "reference"
    / "galaxytools"
    / "tools"
    / "GraphClust"
    / "CMFinder"
    / "test-data"
)
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "cmfinder"

HAS_TOOLS = shutil.which("cmfinder") is not None and shutil.which("RNAalifold") is not None
requires_tools = pytest.mark.skipif(
    not HAS_TOOLS, reason="cmfinder/RNAalifold binaries not available"
)


def parse_stockholm(text: str) -> tuple[dict[str, str], str, list[str]]:
    """Split a stockholm string into (name->seq rows, SS_cons structure,
    row-name order).  Rows are the non-# lines between the header and //;
    other annotations (#=GF/#=GS/#=GR/#=GC) are skipped except SS_cons.

    Tolerates both formats seen here: the mloc2stockholm ``.sth`` output
    (``# STOCKHOLM 1.0\\n\\n`` ... ``//`` with no trailing newline) and
    cmfinder 0.2's stdout (annotation block right after the header, trailing
    newline, SS_cons field at a varying offset)."""
    lines = text.split("\n")
    assert lines[0].startswith("# STOCKHOLM 1.0"), lines[0]
    assert lines[-1].strip() == "//" or lines[-2].strip() == "//"
    rows: dict[str, str] = {}
    order: list[str] = []
    ss_cons = ""
    for line in lines[1:]:
        s = line.strip()
        if not s or s == "//":
            continue
        if line.startswith(SS_CONS_LABEL):
            ss_cons = line.split(SS_CONS_LABEL, 1)[1].strip()
        elif line.startswith("#"):
            pass  # other annotations
        else:
            name = line.split()[0]
            rows[name] = line.split(None, 1)[1]
            order.append(name)
    return rows, ss_cons, order


# ---------------------------------------------------------------------------
# clustal_to_stockholm (mloc2stockholm.pl split_input=yes port)
# ---------------------------------------------------------------------------


def test_clustal_to_stockholm_golden_order_normalized():
    clustal = (TESTDATA / "in.model.tree.stk").read_text()
    con_struct = (FIXTURES / "model_tree.stk.alifold.golden").read_text()
    out = clustal_to_stockholm(clustal, con_struct)
    perl = (FIXTURES / "model.tree.stk.perl").read_text()

    mine_rows, mine_ss, mine_order = parse_stockholm(out)
    perl_rows, perl_ss, _perl_order = parse_stockholm(perl)

    # same sequence content (row order differs: perl hash vs insertion order)
    assert mine_rows == perl_rows
    assert len(mine_rows) == 6
    # deterministic insertion order == CLUSTALW first-appearance order
    assert mine_order == ["18", "17", "28", "46", "35", "30"]
    # SS_cons structure: ( -> <, ) -> >, . kept, truncated at whitespace
    assert mine_ss == perl_ss
    assert mine_ss.startswith("<<<<<<<..<<<<........>>>>")
    assert len(mine_ss) == 73


def test_clustal_to_stockholm_padding_width():
    clustal = (TESTDATA / "in.model.tree.stk").read_text()
    con_struct = (FIXTURES / "model_tree.stk.alifold.golden").read_text()
    out = clustal_to_stockholm(clustal, con_struct)
    # max(max name len=2, len("#=GC SS_cons")=12) + 10 = 22 columns
    for line in out.split("\n"):
        if line and not line.startswith("#=GC") and not line.startswith("# "):
            if line[0].isdigit():
                assert len(line.split()[0]) == 2
                assert line[21] == " "  # name field is 22 wide (space-padded)
    ss_line = [l for l in out.split("\n") if l.startswith(SS_CONS_LABEL)][0]
    assert ss_line[21] == " "
    assert ss_line[22] == "<"  # structure starts at column 22


def test_clustal_to_stockholm_multiblock_accumulation():
    # two blocks per name + consensus line + banner: rows concatenate per name
    clustal = (
        "CLUSTAL W(1.82) multiple sequence alignment\n"
        "\n"
        "seqA      AC-G\n"
        "seqB      TT-A\n"
        "          ** * \n"
        "\n"
        "seqA      UU--\n"
        "seqB      CC~~\n"
    )
    con_struct = "CONS\n(((..))\n (-1.0 = -0.5 + -0.5)"
    out = clustal_to_stockholm(clustal, con_struct)
    rows, ss, order = parse_stockholm(out)
    assert order == ["seqA", "seqB"]
    assert rows["seqA"] == "AC-GUU--"
    # seqB: "TT-A" + "CC~~" with ~ -> -
    assert rows["seqB"] == "TT-ACC--"
    # structure line 2: (((..)) -> <<<..>> (the energy remainder is cut off)
    assert ss == "<<<..>>"


def test_clustal_to_stockholm_empty_alignment():
    out = clustal_to_stockholm("\n\n", "CONS\n(((..)))\n energy")
    rows, ss, order = parse_stockholm(out)
    assert order == []
    assert rows == {}
    assert ss == "<<<..>>>"
    # no rows -> blankline still defines the width: 12 + 10 = 22
    assert out.split("\n")[2] == SS_CONS_LABEL + " " * 10 + "<<<..>>>"


def test_clustal_to_stockholm_missing_struct_line():
    # con_struct with fewer than two lines -> empty structure (perl: $structure
    # stays "")
    out = clustal_to_stockholm("seqA  ACGT\n", "CONS\n")
    rows, ss, order = parse_stockholm(out)
    assert rows == {"seqA": "ACGT"}
    assert ss == ""


def test_clustal_to_stockholm_long_name_widens_padding():
    clustal = "SEQ1234567890AB  ACGT\n"
    out = clustal_to_stockholm(clustal, "CONS\n((..))\n")
    # max(16, 12) + 10 = 26 columns
    line = out.split("\n")[2]
    assert line == "SEQ1234567890AB" + " " * 10 + "ACGT"
    ss_line = [l for l in out.split("\n") if l.startswith(SS_CONS_LABEL)][0]
    assert ss_line[26:] == "<..>>"


# ---------------------------------------------------------------------------
# write_alifold_consensus (alifold.pl port) — needs RNAalifold
# ---------------------------------------------------------------------------


@requires_tools
def test_alifold_golden(tmp_path):
    aln = TESTDATA / "in.model.tree.stk"
    out = write_alifold_consensus(aln, tmp_path)
    assert out == tmp_path / "in.model.tree.stk.alifold"
    assert out.read_text() == (FIXTURES / "model_tree.stk.alifold.golden").read_text()
    # PS artifacts moved next to the input (RNAalifold --color writes them)
    assert (tmp_path / "in.model.tree.stk.alirna.ps").exists()
    assert (tmp_path / "in.model.tree.stk.ps").exists()
    # no scratch dirs left behind
    assert list(tmp_path.glob("alifold_*")) == []


# ---------------------------------------------------------------------------
# run_cmfinder end-to-end — needs cmfinder + RNAalifold
# ---------------------------------------------------------------------------


@requires_tools
def test_end_to_end_byte_exact(tmp_path):
    out = run_cmfinder(
        TESTDATA / "in.model.tree.stk",
        TESTDATA / "cmfinder.fa",
        tmp_path,
        gap_flag="--g",
        gap_value="1.0",
    )
    assert out == tmp_path / "model.cmfinder.stk"
    # byte-identical to the Galaxy tool's golden test output
    assert out.read_bytes() == (TESTDATA / "model.cmfinder.stk").read_bytes()

    # artifact bookkeeping (cmFinder.py's observable end state)
    assert not (tmp_path / "output").exists()  # CM byproduct removed
    assert (tmp_path / "latest.cm").exists()  # kept (cmfinder 0.2 byproduct)
    assert (tmp_path / "model.tree.stk").exists()  # stockholm intermediate
    assert (tmp_path / "in.model.tree.stk.alifold").exists()
    assert not (tmp_path / "model.cmfinder.stk.sth").exists()  # renamed away

    # the stockholm intermediate carries the converted SS_cons structure
    stk = (tmp_path / "model.tree.stk").read_text()
    rows, ss, order = parse_stockholm(stk)
    assert len(rows) == 6
    assert ss.startswith("<<<<<<<..<<<<........>>>>")


@requires_tools
def test_end_to_end_motiffinder_gap(tmp_path):
    # MotifFinder flavor: --g 0.9 — no golden, but must yield a valid
    # cmfinder-0.2 stockholm alignment
    out = run_cmfinder(
        TESTDATA / "in.model.tree.stk",
        TESTDATA / "cmfinder.fa",
        tmp_path,
        gap_flag="--g",
        gap_value="0.9",
    )
    text = out.read_text()
    assert text.startswith("# STOCKHOLM 1.0\n")
    assert "#=GF AU    CMfinder 0.2" in text
    assert text.endswith("//\n")  # cmfinder stdout ends with a newline
    rows, _ss, _order = parse_stockholm(text)
    assert len(rows) >= 2


@requires_tools
def test_end_to_end_no_gap(tmp_path):
    # cmFinder.py's len(argv) <= 4 path: no --g, cmfinder's own default
    # threshold (probe-verified: output differs from --g 1.0)
    out = run_cmfinder(
        TESTDATA / "in.model.tree.stk",
        TESTDATA / "cmfinder.fa",
        tmp_path,
    )
    text = out.read_text()
    assert "#=GF AU    CMfinder 0.2" in text
    assert text.endswith("//\n")


@requires_tools
def test_resume_skips_existing_output(tmp_path):
    # a non-empty model.cmfinder.stk short-circuits the stage — proven by
    # passing a nonexistent input that would blow up if the stage ran
    (tmp_path / "model.cmfinder.stk").write_text("# STOCKHOLM 1.0\n//\n")
    out = run_cmfinder(
        tmp_path / "does_not_exist.stk",
        tmp_path / "also_missing.fa",
        tmp_path,
        gap_flag="--g",
        gap_value="1.0",
    )
    assert out == tmp_path / "model.cmfinder.stk"
    # nothing else was created
    assert sorted(p.name for p in tmp_path.iterdir()) == ["model.cmfinder.stk"]


def test_gap_args_must_pair(tmp_path):
    with pytest.raises(ValueError, match="together"):
        run_cmfinder(
            tmp_path / "x.stk", tmp_path / "x.fa", tmp_path, gap_flag="--g"
        )
    with pytest.raises(ValueError, match="together"):
        run_cmfinder(
            tmp_path / "x.stk", tmp_path / "x.fa", tmp_path, gap_value="1.0"
        )