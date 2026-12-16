"""Tests for the R2R consensus-diagram stage (the new per-cluster feature).

Two tiers:

* **Unit tests** (no binaries): ``R2RParams.consensus_args`` / threshold
  formatting, argv plumbing via a stubbed ``run_cmd``, invalid output format,
  and the empty-member-cluster failure path (recorded, never raised).
* **Integration tests** (require ``cmbuild`` + ``cmalign`` + ``r2r``; skipped
  otherwise): the full cmalign -> r2r-consensus -> r2r-render chain on the
  CMFinder RF00005 test-data.  The CM is built with ``cmbuild`` only —
  cmalign, unlike cmsearch, does not require calibration — keeping the suite
  fast.  Members are the 16 sequences of ``model.cmfinder.stk`` (the true
  RF00005 positives), written out as a plain FASTA.

A final tier renders R2R's own ``demo1.sto`` (shipped in the r2r package's
share directory) through the consensus + render steps, exercising r2r without
cmalign.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from graphclust2.stages import r2r as r2r_mod
from graphclust2.stages.r2r import (
    R2RClusterSpec,
    R2RParams,
    add_legend,
    build_alignment,
    compute_consensus,
    render,
    run_r2r_for_cluster,
    run_r2r_stage,
    _fmt,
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

HAS_TOOLS = all(
    shutil.which(b) is not None for b in ("cmbuild", "cmalign", "r2r")
)
requires_tools = pytest.mark.skipif(
    not HAS_TOOLS, reason="cmbuild/cmalign/r2r binaries not available"
)

DEMO_STO = Path(sys.prefix) / "share" / "demo1.sto"
requires_demo = pytest.mark.skipif(
    not DEMO_STO.exists(), reason="r2r demo1.sto not found in share dir"
)


def _stk_to_fasta(stk: Path, out_fa: Path) -> Path:
    """Write the sequences of a Stockholm file as a plain FASTA (name = first
    token).  The stk is an *alignment*, so gap characters (``-`` deletions,
    ``.`` inserts) are stripped — cmalign wants raw, unaligned sequences."""
    seqs: dict[str, str] = {}
    order: list[str] = []
    for line in stk.read_text().splitlines():
        if not line.strip() or line.startswith(("#", "//")):
            continue
        parts = line.split(None, 1)
        name = parts[0]
        seq = parts[1].replace(" ", "") if len(parts) > 1 else ""
        seq = seq.replace("-", "").replace(".", "")
        if name not in seqs:
            seqs[name] = ""
            order.append(name)
        seqs[name] += seq
    out_fa.write_text("".join(f">{n}\n{seqs[n]}\n" for n in order))
    return out_fa


@pytest.fixture(scope="module")
def cm(tmp_path_factory):
    """RF00005 covariance model built from the CMFinder test alignment
    (uncalibrated is fine for cmalign)."""
    outdir = tmp_path_factory.mktemp("r2r_cm")
    cm_path = outdir / "model.cmfinder.cm"
    run_cmd(
        ["cmbuild", "--fast", "--symfrac", "0.5", "--wpb", "--enone",
         "-F", str(cm_path), str(STK)],
        capture=True,
    )
    return cm_path


@pytest.fixture(scope="module")
def member_fasta(tmp_path_factory):
    """The 16 true RF00005 positives (the stk's aligned sequences) as FASTA."""
    outdir = tmp_path_factory.mktemp("r2r_members")
    return _stk_to_fasta(STK, outdir / "rf00005_members.fa")


# ---------------------------------------------------------------- unit tests

def test_fmt_thresholds():
    assert _fmt(0.97) == "0.97"
    assert _fmt(0.9) == "0.9"
    assert _fmt(1.0) == "1"          # integers: no decimal point
    assert _fmt(0.5) == "0.5"
    assert _fmt(0.1) == "0.1"
    assert _fmt(0) == "0"


def test_consensus_args_default():
    """The manual §4.1 recommended command: 3 identity levels @ .97/.9/.75,
    4 presence levels @ .97/.9/.75/.5, max-non-canon 0.1."""
    assert R2RParams().consensus_args() == [
        "3", "0.97", "0.9", "0.75",
        "4", "0.97", "0.9", "0.75", "0.5",
        "0.1",
    ]


def test_consensus_args_custom():
    p = R2RParams(
        identity_thresholds=(0.9, 0.8),
        present_thresholds=(0.9, 0.5),
        max_non_canon=0.2,
    )
    assert p.consensus_args() == ["2", "0.9", "0.8", "2", "0.9", "0.5", "0.2"]


def test_build_alignment_argv(tmp_path, monkeypatch):
    """cmalign is invoked with -o <out> <cm> <fa> (+ flag plumbing)."""
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append([str(c) for c in cmd])
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(r2r_mod, "run_cmd", fake_run)
    out = build_alignment("cm.cm", "fa.fa", tmp_path / "a.sto")
    assert out == tmp_path / "a.sto"
    cmd = calls[0]
    assert cmd == ["cmalign", "-o", str(tmp_path / "a.sto"), "cm.cm", "fa.fa"]

    calls.clear()
    build_alignment(
        "cm.cm", "fa.fa", tmp_path / "a.sto",
        R2RParams(global_aln=True, noprob=True, matchonly=True),
    )
    cmd = calls[0]
    assert "-g" in cmd and "--noprob" in cmd and "--matchonly" in cmd


def test_compute_consensus_argv(tmp_path, monkeypatch):
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append([str(c) for c in cmd])
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(r2r_mod, "run_cmd", fake_run)
    compute_consensus("in.sto", tmp_path / "cons.sto")
    cmd = calls[0]
    assert cmd[:4] == [
        "r2r", "--GSC-weighted-consensus", "in.sto", str(tmp_path / "cons.sto"),
    ]
    assert cmd[4:14] == [
        "3", "0.97", "0.9", "0.75", "4", "0.97", "0.9", "0.75", "0.5", "0.1",
    ]
    # consensus mode never prints the usage warning; the flag (a no-op) stays
    # trailing — it must NOT precede --GSC-weighted-consensus, which breaks
    # r2r's mode detection
    assert cmd[-1] == "--disable-usage-warning"

    calls.clear()
    compute_consensus(
        "in.sto", tmp_path / "cons.sto",
        R2RParams(disable_usage_warning=False),
    )
    assert "--disable-usage-warning" not in calls[0]


def test_render_argv(tmp_path, monkeypatch):
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append([str(c) for c in cmd])
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(r2r_mod, "run_cmd", fake_run)
    render("cons.sto", tmp_path / "d.svg")
    cmd = calls[0]
    # flag BEFORE the positional args — a trailing --disable-usage-warning is
    # ignored by r2r's parser and the disclaimer text ends up drawn in the
    # SVG (regression: MqsRNA run, 2026-12-16)
    assert cmd[:4] == [
        "r2r", "--disable-usage-warning", "cons.sto", str(tmp_path / "d.svg"),
    ]


def test_invalid_output_format(tmp_path):
    with pytest.raises(ValueError, match="output_format"):
        run_r2r_for_cluster("cm.cm", "fa.fa", tmp_path, "x",
                            R2RParams(output_format="png"))


def test_empty_member_cluster_recorded_not_raised(tmp_path):
    """A cluster with no members must not raise and must not shell out."""
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    res = run_r2r_for_cluster("missing.cm", empty, tmp_path / "out", "c1")
    assert res.ok is False
    assert res.n_members == 0
    assert "no member sequences" in res.error
    assert res.diagram is None


def test_make_png_no_converter(tmp_path, monkeypatch):
    monkeypatch.setattr(r2r_mod.shutil, "which", lambda name: None)
    svg = tmp_path / "d.svg"
    svg.write_text("<svg></svg>")
    assert r2r_mod._make_png(svg) is None


# ------------------------------------------------- column-tile merging (unit)

# a cmfinder/cmalign-style tiled alignment: two ragged blocks holding the same
# sequences in the same order (consecutive column ranges of one alignment)
_TILED_STO = """# STOCKHOLM 1.0
#=GF AU Infernal 1.1.5
#=GS seq1 DE RESULT 1 SCORE 9.9

seq1            ACGU..ACGU
#=GR seq1 PP    *******..*
#=GC SS_cons    ((..))
#=GC RF         acgu..acgu

seq1            ACGU
#=GR seq1 PP    ****
#=GC SS_cons    ->>
#=GC RF         acgu
//
"""


def test_untile_merges_ragged_blocks(tmp_path):
    sto = tmp_path / "aln.sto"
    sto.write_text(_TILED_STO)
    n = r2r_mod._untile_stockholm(sto)
    assert n == 2
    text = sto.read_text()
    assert text.count("//") == 1
    # one sequence row, payloads concatenated column-wise (no separators)
    assert "seq1            ACGU..ACGUACGU" in text
    assert "#=GR seq1 PP    *******..*****" in text
    assert "#=GC SS_cons    ((..))->>" in text
    assert "#=GC RF         acgu..acguacgu" in text
    # headers kept once
    assert text.count("#=GF AU") == 1
    assert text.count("#=GS seq1") == 1


def test_untile_single_block_unchanged(tmp_path):
    sto = tmp_path / "aln.sto"
    single = "# STOCKHOLM 1.0\nseq1   ACGU\n#=GC SS_cons  ((..))\n//\n"
    sto.write_text(single)
    assert r2r_mod._untile_stockholm(sto) == 1
    assert sto.read_text() == single


def test_untile_equal_width_blocks_unchanged(tmp_path):
    # same width in both blocks: not the ragged-tile case -> untouched
    sto = tmp_path / "aln.sto"
    two_equal = (
        "# STOCKHOLM 1.0\n"
        "seq1   ACGU\n"
        "seq2   UGCA\n"
        "\n"
        "seq1   ACGU\n"
        "seq2   UGCA\n"
        "//\n"
    )
    sto.write_text(two_equal)
    assert r2r_mod._untile_stockholm(sto) == 1
    assert sto.read_text() == two_equal


def test_untile_differing_row_counts_unchanged(tmp_path):
    sto = tmp_path / "aln.sto"
    bad = (
        "# STOCKHOLM 1.0\n"
        "seq1   ACGU\n"
        "#=GC SS_cons  ((..))\n"
        "\n"
        "seq1   ACGU\n"
        "//\n"
    )
    sto.write_text(bad)
    assert r2r_mod._untile_stockholm(sto) == 1
    assert sto.read_text() == bad


def test_untile_differing_names_unchanged(tmp_path):
    sto = tmp_path / "aln.sto"
    bad = (
        "# STOCKHOLM 1.0\n"
        "seq1   ACGU\n"
        "\n"
        "seq2   ACGU\n"
        "//\n"
    )
    sto.write_text(bad)
    assert r2r_mod._untile_stockholm(sto) == 1
    assert sto.read_text() == bad


# ------------------------------------------------- broken-pair render retry (unit)


def _stub_chain(tmp_path, monkeypatch, render_fails_with: str | None,
                n_renders: int = 1):
    """Stub cmalign/consensus/render; render raises ``render_fails_with`` on
    its first call (if any) and then 'succeeds' by writing the diagram."""
    member_fa = tmp_path / "members.fa"
    member_fa.write_text(">s1\nACGU\n>s2\nACGU\n")

    def fake_build(cm, fa, aln, params):
        aln.write_text("# STOCKHOLM 1.0\ns1 ACGU\n//\n")

    def fake_consensus(aln, cons, params):
        cons.write_text(
            "# STOCKHOLM 1.0\n#=GF ID    test\ns1 ACGU\ns2 ACGU\n//\n"
        )

    calls = {"render": 0}

    def fake_render(cons, out, params=None):
        calls["render"] += 1
        if calls["render"] == 1 and render_fails_with is not None:
            raise RuntimeError(render_fails_with)
        Path(out).write_text("<svg>fake</svg>")
        return Path(out)

    monkeypatch.setattr(r2r_mod, "build_alignment", fake_build)
    monkeypatch.setattr(r2r_mod, "compute_consensus", fake_consensus)
    monkeypatch.setattr(r2r_mod, "render", fake_render)
    return member_fa, calls


def test_enable_auto_break_pairs_inserts_gf_line(tmp_path):
    cons = tmp_path / "c.cons.sto"
    cons.write_text("# STOCKHOLM 1.0\n#=GF ID    x\ns1 ACGU\n//\n")
    r2r_mod._enable_auto_break_pairs(cons)
    lines = cons.read_text().splitlines()
    assert r2r_mod._AUTO_BREAK_PAIRS_GF in lines
    # inserted among the annotations, before the first sequence line
    assert lines.index(r2r_mod._AUTO_BREAK_PAIRS_GF) < lines.index("s1 ACGU")
    # idempotent-enough: the alignment stays parseable (annotation order free)
    assert lines[0] == "# STOCKHOLM 1.0"


def test_render_retry_on_broken_pairs(tmp_path, monkeypatch):
    member_fa, calls = _stub_chain(
        tmp_path, monkeypatch,
        "ERROR: One or more pairs is getting broken by one side getting "
        "deleted ... Consider using \"#=GF R2R keep allpairs\".",
    )
    res = run_r2r_for_cluster("cm.cm", member_fa, tmp_path / "out", "c1")
    assert res.ok, res.error
    assert calls["render"] == 2  # failed once, retried once
    cons_text = (tmp_path / "out" / "c1.cons.sto").read_text()
    assert r2r_mod._AUTO_BREAK_PAIRS_GF in cons_text


def test_render_no_retry_on_other_error(tmp_path, monkeypatch):
    member_fa, calls = _stub_chain(
        tmp_path, monkeypatch, "ERROR: some unrelated r2r failure"
    )
    res = run_r2r_for_cluster("cm.cm", member_fa, tmp_path / "out", "c1")
    assert res.ok is False
    assert calls["render"] == 1  # not retried
    cons_text = (tmp_path / "out" / "c1.cons.sto").read_text()
    assert r2r_mod._AUTO_BREAK_PAIRS_GF not in cons_text  # file untouched


def test_render_retry_can_be_disabled(tmp_path, monkeypatch):
    member_fa, calls = _stub_chain(
        tmp_path, monkeypatch,
        "One or more pairs is getting broken by one side getting deleted",
    )
    res = run_r2r_for_cluster(
        "cm.cm", member_fa, tmp_path / "out", "c1",
        R2RParams(auto_break_pairs_retry=False),
    )
    assert res.ok is False
    assert calls["render"] == 1


# --------------------------------------------- colour legend post-processing

_MIN_SVG = """\
<svg
   xmlns="http://www.w3.org/2000/svg"
   version="1.0"
   width="400"
   height="60"
   id="svg2403"
   xml:space="preserve">
<text x="0" y="10">
  <tspan x="0" y="10" fill="#d90000" font-family="Bitstream Vera Sans" font-size="7.5">A</tspan>
</text>
</svg>
"""


def _svg_root(text: str) -> str:
    """The ``<svg ...>`` root tag itself."""
    return text[:text.index(">") + 1]


def _svg_body(text: str) -> str:
    """Everything between the root tag and ``</svg>`` — the diagram itself."""
    start = text.index(">", text.index("<svg")) + 1
    return text[start:text.rindex("</svg>")]


def test_add_legend_appends_group_and_grows_canvas(tmp_path):
    p = tmp_path / "1.svg"
    p.write_text(_MIN_SVG)
    out = add_legend(p, R2RParams())
    assert out == p
    text = p.read_text()
    # the diagram's own content is byte-identical — the legend is appended
    # right before </svg>, only the root tag changes (taller canvas)
    assert _svg_body(text).startswith(_svg_body(_MIN_SVG))
    old_root, new_root = _svg_root(_MIN_SVG), _svg_root(text)
    h_new = float(re.search(r'height="([\d.]+)"', new_root).group(1))
    assert h_new > float(re.search(r'height="([\d.]+)"', old_root).group(1))
    assert 'width="400"' in new_root  # legend fits, width untouched
    # the legend carries every channel's colours, at one font size
    legend = text[text.index('id="graphclust2-legend"'):]
    for color in ("#d90000", "#807b88", "#ffffff",
                  "#ffd8d8", "#c8d8fa", "#d7efc5"):
        assert color in legend
    assert legend.rstrip().endswith("</svg>")
    ET.fromstring(text)  # the annotated diagram is still well-formed XML


def test_add_legend_idempotent(tmp_path):
    p = tmp_path / "1.svg"
    p.write_text(_MIN_SVG)
    add_legend(p)
    first = p.read_text()
    add_legend(p)
    assert p.read_text() == first  # a diagram that already has one is kept


def test_add_legend_widens_narrow_canvas(tmp_path):
    p = tmp_path / "narrow.svg"
    p.write_text(_MIN_SVG.replace('width="400"', 'width="50"'))
    add_legend(p)
    root = _svg_root(p.read_text())
    assert float(re.search(r'width="([\d.]+)"', root).group(1)) > 50


def test_add_legend_thresholds_from_params(tmp_path):
    p = tmp_path / "custom.svg"
    p.write_text(_MIN_SVG)
    params = R2RParams(identity_thresholds=(0.95,),
                       present_thresholds=(0.9, 0.8, 0.7, 0.4))
    add_legend(p, params)
    text = p.read_text()
    legend = text[text.index('id="graphclust2-legend"'):]
    for pct in ("&#8805;95%", "&#8805;90%", "&#8805;80%", "&#8805;70%",
                "&#8805;40%"):
        assert pct in legend
    assert "&#8805;97%" not in legend  # the defaults are gone


def test_add_legend_rejects_non_svg(tmp_path):
    p = tmp_path / "diagram.pdf"
    p.write_bytes(b"%PDF-1.4\n")
    with pytest.raises(ValueError):
        add_legend(p)


def test_add_legend_off_by_default():
    assert R2RParams().add_legend is False


# ------------------------------------------------- integration (real tools)

@requires_tools
def test_end_to_end_svg(tmp_path, cm, member_fasta):
    res = run_r2r_for_cluster(cm, member_fasta, tmp_path / "r2r", "1")
    assert res.ok, res.error
    assert res.n_members == 16
    assert res.alignment is not None and res.alignment.exists()
    assert res.consensus is not None and res.consensus.exists()
    assert res.diagram is not None and res.diagram.name == "1.svg"
    svg = res.diagram.read_text()
    assert svg.lstrip().startswith("<svg")
    assert "</svg>" in svg
    assert len(svg) > 1000  # a real diagram, not an empty shell
    # resume marker written
    assert (tmp_path / "r2r" / "1.r2r.done").exists()


@requires_tools
def test_alignment_carries_ss_cons(tmp_path, cm, member_fasta):
    """cmalign's Stockholm must carry the model's consensus structure — the
    annotation r2r's GSC-consensus step requires."""
    res = run_r2r_for_cluster(cm, member_fasta, tmp_path / "r2r", "1")
    assert res.ok, res.error
    text = res.alignment.read_text()
    assert "#=GC SS_cons" in text
    assert text.startswith("# STOCKHOLM 1.0")
    # all 16 members aligned
    names = {
        ln.split()[0] for ln in text.splitlines()
        if ln.strip() and not ln.startswith(("#", "//"))
    }
    assert len(names) == 16


@requires_tools
def test_consensus_annotations(tmp_path, cm, member_fasta):
    """The GSC-weighted-consensus step must annotate conservation,
    covariation and weighting as the r2r manual documents."""
    res = run_r2r_for_cluster(cm, member_fasta, tmp_path / "r2r", "1")
    assert res.ok, res.error
    text = res.consensus.read_text()
    assert "#=GC cons" in text
    assert "#=GC conss" in text
    assert "#=GC cov_SS_cons" in text
    assert "#=GF NUM_COV" in text
    assert "#=GF USED_GSC TRUE" in text
    # the original alignment + SS_cons are preserved in the annotated copy
    assert "#=GC SS_cons" in text


@requires_tools
def test_resume_skips_completed_cluster(tmp_path, cm, member_fasta):
    outdir = tmp_path / "r2r"
    first = run_r2r_for_cluster(cm, member_fasta, outdir, "1")
    assert first.ok
    mtime = first.diagram.stat().st_mtime_ns
    again = run_r2r_for_cluster(cm, member_fasta, outdir, "1")
    assert again.ok
    assert again.diagram == first.diagram
    assert again.diagram.stat().st_mtime_ns == mtime  # nothing re-run
    # force=True redoes the work
    forced = run_r2r_for_cluster(cm, member_fasta, outdir, "1", force=True)
    assert forced.ok and forced.diagram.exists()


@requires_tools
def test_pdf_output_format(tmp_path, cm, member_fasta):
    res = run_r2r_for_cluster(
        cm, member_fasta, tmp_path / "r2r", "1",
        R2RParams(output_format="pdf"),
    )
    assert res.ok, res.error
    assert res.diagram.name == "1.pdf"
    assert res.diagram.read_bytes().startswith(b"%PDF")


@requires_tools
def test_end_to_end_with_legend(tmp_path, cm, member_fasta):
    """The default render carries no legend; add_legend post-processes the
    rendered SVG in place (well-formed XML, legend appended)."""
    plain = run_r2r_for_cluster(cm, member_fasta, tmp_path / "plain", "1")
    assert plain.ok, plain.error
    assert "graphclust2-legend" not in plain.diagram.read_text()

    res = run_r2r_for_cluster(
        cm, member_fasta, tmp_path / "r2r", "1",
        R2RParams(add_legend=True),
    )
    assert res.ok, res.error
    svg = res.diagram.read_text()
    assert 'id="graphclust2-legend"' in svg
    ET.fromstring(svg)


@requires_tools
def test_stage_mixed_batch(tmp_path, cm, member_fasta):
    """One good cluster + one empty-member cluster: the batch completes,
    the failure is recorded, nothing is raised."""
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    specs = [
        R2RClusterSpec(cm=cm, member_fasta=member_fasta, name="1"),
        R2RClusterSpec(cm=cm, member_fasta=empty, name="2"),
    ]
    res = run_r2r_stage(specs, tmp_path / "r2r")
    assert res.n_ok == 1
    assert res.n_failed == 1
    by_name = {r.name: r for r in res.results}
    assert by_name["1"].ok and by_name["1"].diagram.exists()
    assert not by_name["2"].ok and "no member sequences" in by_name["2"].error


@requires_tools
def test_missing_cm_recorded_not_raised(tmp_path, member_fasta):
    res = run_r2r_for_cluster(
        tmp_path / "does_not_exist.cm", member_fasta, tmp_path / "r2r", "1"
    )
    assert res.ok is False
    assert res.error  # some diagnostic recorded


# ------------------------------------------------------ r2r-only demo tier

@requires_demo
def test_demo1_consensus_and_render(tmp_path):
    """R2R's own demo alignment (carries SS_cons) through the consensus +
    render steps — exercises r2r without cmalign."""
    cons = compute_consensus(DEMO_STO, tmp_path / "demo1.cons.sto")
    assert cons.exists()
    text = cons.read_text()
    assert "#=GC cons" in text and "#=GF USED_GSC" in text
    svg = render(cons, tmp_path / "demo1.svg")
    assert svg.exists()
    assert svg.read_text().lstrip().startswith("<svg")