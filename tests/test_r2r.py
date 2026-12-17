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


# ------------------------------------- letter-overlap detection & fix (unit)


def test_gc_row_extracts_value_or_none():
    lines = [
        "# STOCKHOLM 1.0",
        "#=GC SS_cons     ..(((......)))..",
        "#=GC cons        AAGGGCAUAUUCCCAA",
        "#=GC conss       0000000000000000",
        "#=GC cov_SS_cons ................",
    ]
    assert r2r_mod._gc_row(lines, "SS_cons") == "..(((......))).."
    assert r2r_mod._gc_row(lines, "cons") == "AAGGGCAUAUUCCCAA"
    # 'cons' must not pick up the 'conss' row (the regex anchors on whitespace)
    assert r2r_mod._gc_row(lines, "absent") is None
    # trailing whitespace is stripped
    assert r2r_mod._gc_row(["#=GC cons    AAGG  "], "cons") == "AAGG"


def test_find_overlaps_threshold_placeholder_and_sort():
    P = r2r_mod._LayoutPoint
    # 0.05 in = 3.6 pt apart: overlapping at a 5.5 pt threshold, not at 3.0 pt
    points = [P(0, "A", 0.0, 0.0), P(1, "U", 0.05, 0.0), P(2, "n", 0.05, 0.0)]
    ov = r2r_mod._find_overlaps(points, 5.5)
    assert [(a, b) for a, b, _ in ov] == [(0, 1)]  # 'n' placeholder excluded
    assert r2r_mod._find_overlaps(points, 3.0) == []
    assert r2r_mod._find_overlaps([], 5.5) == []
    # sorted by ascending distance: 1.44 < 3.6 < 5.04 pt
    pts = [P(0, "A", 0.0, 0.0), P(1, "U", 0.07, 0.0), P(2, "G", 0.02, 0.0)]
    ov2 = r2r_mod._find_overlaps(pts, 5.5)
    assert [(a, b) for a, b, _ in ov2] == [(0, 2), (1, 2), (0, 1)]


def test_parse_layout_first_drawing_only(tmp_path):
    info = tmp_path / "x.info"
    rows = [
        "drawingName\tfirst",
        "posToAlignCol\t3",
        "0\t10",
        "1\t11",
        "2\t12",
        "layout\t3",
        "0\tA\t0.1\t0.2\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0",
        "1\tU\t0.2\t0.2\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0",
        "2\tn\t0.3\t0.2\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0",
        # a second drawing must be ignored — the consensus input has one
        "drawingName\tsecond",
        "posToAlignCol\t1",
        "0\t99",
        "layout\t1",
        "0\tC\t9.9\t9.9",
    ]
    info.write_text("\n".join(rows) + "\n")
    pos_to_col, points = r2r_mod._parse_layout(info)
    assert pos_to_col == {0: 10, 1: 11, 2: 12}
    assert [(p.pos, p.char) for p in points] == [(0, "A"), (1, "U"), (2, "n")]
    assert points[0].x == pytest.approx(0.1)
    assert points[0].y == pytest.approx(0.2)


def test_parse_layout_skips_short_rows(tmp_path):
    info = tmp_path / "y.info"
    info.write_text(
        "drawingName\tt\n"
        "posToAlignCol\t2\n0\t5\n1\t6\n"
        "layout\t3\n"
        "0\tA\t0.1\t0.2\n"      # well-formed (4 fields)
        "1\tU\t0.3\n"           # too short -> skipped, still consumes a row
        "2\tG\t0.4\t0.5\t0\n"  # extra flag fields ignored
    )
    pos_to_col, points = r2r_mod._parse_layout(info)
    assert pos_to_col == {0: 5, 1: 6}
    assert [p.pos for p in points] == [0, 2]


def test_pair_list():
    assert r2r_mod._pair_list("..(((......)))..") == [
        (2, 13), (3, 12), (4, 11)
    ]
    assert r2r_mod._pair_list(")...((") == []   # unmatched closers dropped
    assert r2r_mod._pair_list("(((...") == []   # unmatched openers dropped
    assert r2r_mod._pair_list("...") == []
    # a closer binds to the nearest matching opener above it
    assert r2r_mod._pair_list("([(])") == [(1, 3), (2, 4)]


def test_one_sided_bulges_finds_5prime_bulge():
    # outer stem 3 bp + inner stem 2 bp + 2-nt bulge on the inner stem's 5'
    # side; the region must be found once (deduplicated across outer pairs)
    ss = "(((" + ".." + "((" + ".." + "))" + ")))"
    assert r2r_mod._one_sided_bulges(ss) == [(3, 4)]


def test_one_sided_bulges_rejects_symmetric_loop():
    # same shape, but the 3' side of the inner stem also holds drawn columns
    # (an internal loop, not a bulge)
    ss = "(((" + ".." + "((" + ".." + "))" + "." + ")))"
    assert r2r_mod._one_sided_bulges(ss) == []


def test_one_sided_bulges_rejects_bracket_region():
    # region between two consecutive inner pairs contains a bracket column —
    # a multiloop, not a bulge (cf. the spurious (73,111) region on cluster_3)
    ss = "(." + "((" + "." + ")" + "(." + ")" + "." + "))"
    assert r2r_mod._one_sided_bulges(ss) == []


def test_one_sided_bulges_no_pairs():
    assert r2r_mod._one_sided_bulges("................") == []
    assert r2r_mod._one_sided_bulges("") == []


_FIXTURE_CONS_LINES = [
    "# STOCKHOLM 1.0",
    "#=GF ID    test",
    "#=GC SS_cons     ..(((......)))..",
    "#=GC cons        AAGGGCAUAUUCCCAA",
    "s1               AAGGGCAUAUUCCCAA",
    "//",
]


def test_inject_var_backbone_lines_ordering():
    out = r2r_mod._inject_var_backbone_lines(_FIXTURE_CONS_LINES, 4, 9)
    si = out.index("#=GC SS_cons     ..(((......)))..")
    # LABEL immediately after SS_cons, command immediately after LABEL
    # (r2r ignores drawing commands whose labels it has not seen yet)
    assert out[si + 1].startswith("#=GC R2R_LABEL")
    assert out[si + 2] == "#=GF R2R var_backbone_range Z Y"
    label = out[si + 1].split(None, 2)[2]
    assert len(label) == 16
    assert label[4] == "Z" and label[9] == "Y"
    assert label.count(".") == 14
    # every original row survives, in order
    assert [l for l in out
            if l != "#=GF R2R var_backbone_range Z Y"
            and not l.startswith("#=GC R2R_LABEL")] == _FIXTURE_CONS_LINES


def test_inject_place_explicit_lines_ordering():
    out = r2r_mod._inject_place_explicit_lines(_FIXTURE_CONS_LINES, 2, 9, -14)
    si = out.index("#=GC SS_cons     ..(((......)))..")
    assert out[si + 1].startswith("#=GC R2R_LABEL")
    assert out[si + 2] == "#=GF R2R place_explicit Y X 0 0 0 0 -14 0"
    label = out[si + 1].split(None, 2)[2]
    assert label[2] == "X" and label[9] == "Y"
    # float distances keep their precision
    out2 = r2r_mod._inject_place_explicit_lines(_FIXTURE_CONS_LINES, 2, 9, 12.5)
    si2 = out2.index("#=GC SS_cons     ..(((......)))..")
    assert out2[si2 + 2] == "#=GF R2R place_explicit Y X 0 0 0 0 12.5 0"


def test_inject_rejects_missing_or_duplicate_rows():
    with pytest.raises(ValueError, match="SS_cons"):
        r2r_mod._inject_var_backbone_lines(
            ["# STOCKHOLM 1.0", "s1 ACGU", "//"], 1, 2
        )
    once = r2r_mod._inject_var_backbone_lines(_FIXTURE_CONS_LINES, 4, 9)
    with pytest.raises(ValueError, match="R2R_LABEL"):
        r2r_mod._inject_r2r_drawing(once, {2: "Q"}, ["set_dir Q 0"])


def test_with_dump_row_inserts_before_first_sequence():
    out = r2r_mod._with_dump_row(_FIXTURE_CONS_LINES, Path("/tmp/x.info"))
    i = out.index("#=GF R2R SetDrawingParam dumpInfoFile /tmp/x.info")
    assert out[i + 1] == "s1               AAGGGCAUAUUCCCAA"
    assert out[:i] == _FIXTURE_CONS_LINES[:i]
    assert out[-1] == "//"


def test_overlap_fix_param_defaults():
    p = r2r_mod.R2RParams()
    assert p.fix_overlaps is True
    assert p.overlap_min_dist_pt == 5.5
    assert p.vbr_min_bulge_cols == 10
    assert p.place_explicit_fallback is True
    res = r2r_mod.R2RClusterResult(
        name="x", outdir=Path("."), alignment=None, consensus=None,
        diagram=None, png=None, n_members=0, ok=True,
    )
    assert res.overlap_fix is None


def test_fix_letter_overlaps_render_failure_keeps_render(tmp_path,
                                                         monkeypatch):
    """A failing r2r inside the chain must not abort: the existing diagram and
    consensus stay untouched and the fix call returns None."""
    cons = tmp_path / "c.cons.sto"
    cons.write_text("\n".join(_FIXTURE_CONS_LINES) + "\n")
    before_cons = cons.read_text()
    diagram = tmp_path / "c.svg"
    diagram.write_bytes(b"<svg>original</svg>")

    def boom(*args, **kwargs):
        raise RuntimeError("r2r exploded")

    monkeypatch.setattr(r2r_mod, "render", boom)
    assert r2r_mod._fix_letter_overlaps(
        cons, diagram, "c", r2r_mod.R2RParams()) is None
    assert diagram.read_bytes() == b"<svg>original</svg>"
    assert cons.read_text() == before_cons


def test_fix_letter_overlaps_missing_consensus_rows(tmp_path):
    cons = tmp_path / "c.cons.sto"
    cons.write_text("# STOCKHOLM 1.0\ns1 ACGU\n//\n")
    diagram = tmp_path / "c.svg"
    diagram.write_bytes(b"<svg>original</svg>")
    assert r2r_mod._fix_letter_overlaps(
        cons, diagram, "c", r2r_mod.R2RParams()) is None
    assert diagram.read_bytes() == b"<svg>original</svg>"


def test_run_cluster_records_overlap_fix(tmp_path, monkeypatch):
    member_fa, _calls = _stub_chain(tmp_path, monkeypatch, None)
    seen = []

    def fake_fix(cons, diagram, name, params):
        seen.append(name)
        return "var_backbone_range"

    monkeypatch.setattr(r2r_mod, "_fix_letter_overlaps", fake_fix)
    res = run_r2r_for_cluster(tmp_path / "cm.cm", member_fa,
                              tmp_path / "r2r", "1")
    assert res.ok, res.error
    assert res.overlap_fix == "var_backbone_range"
    assert seen == ["1"]


def test_run_cluster_overlap_fix_can_be_disabled(tmp_path, monkeypatch):
    member_fa, _calls = _stub_chain(tmp_path, monkeypatch, None)
    called = []
    monkeypatch.setattr(
        r2r_mod, "_fix_letter_overlaps",
        lambda *a, **k: called.append(1) or "var_backbone_range",
    )
    res = run_r2r_for_cluster(
        tmp_path / "cm.cm", member_fa, tmp_path / "r2r", "1",
        params=r2r_mod.R2RParams(fix_overlaps=False),
    )
    assert res.ok, res.error
    assert res.overlap_fix is None
    assert called == []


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


# ------------------------------------------------- overlap-fix integration

# Minimal consensus fixture reproducing the MqsRNA cluster_3 5'-bulge letter
# overlaps (r2r 1.0.6 draws 9 letter pairs closer than 5.5 pt).  Only the GC
# rows and one sequence row are needed — r2r's layout is driven by the
# consensus rows, so the full 116-member consensus file is not required.
_FIX_SS = (
    '::::::..:...((---.----...------(((((((((((-.(((,,<<<<<..-.--'
    '.-<<<<<<<-<<<__._.____________.>>>.>>>>>.>>>>>>>,,,.<<<<.<<<'
    '<<__________~~~~~~~~~~~~>>>>.>>--->>>,.,))))))))))))))))::::'
    '::::'
)
_FIX_CONS = (
    '-nUYGA--U---UCCGC-YCUY---CRGUUACGGGCGGGAGCA-GCGACCGCCR--R-CA'
    '-nGRAACAGYGUCRA-n-nCUACCCCAACG-GAC-CUGUU-UUCGGCGAUG-GCYY-GGC'
    'CAYGAYnYnYUC------------UGGC-nnnYRRGCA-ACGCGCUCYCGYCCGGnUUUU'
    'nUUY'
)
_FIX_CONSS = (
    '033333003000232110233100022222211111111111201112111112001023'
    '013132121311133010432211111111011101112103231111131011330211'
    '123223333333000000000000211201443131130211132111111111211111'
    '2123'
)
_FIX_COV = (
    '............?2.................0001001111?..000..0000?......'
    '..??12010.010..................010.01021.???0000....00??.?10'
    '10......................0101.??...?00...000?11110010002?....'
    '....'
)


def _overlap_fixture_sto() -> str:
    return (
        "# STOCKHOLM 1.0\n"
        "#=GC SS_cons            " + _FIX_SS + "\n"
        "#=GC cov_SS_cons        " + _FIX_COV + "\n"
        "#=GC conss              " + _FIX_CONSS + "\n"
        "#=GC cons               " + _FIX_CONS + "\n"
        "s1                      " + _FIX_CONS + "\n"
        "//\n"
    )


def _count_overlaps(cons: Path, workdir: Path) -> int:
    """Render ``cons`` with a layout dump and count the overlapping letter
    pairs (< R2RParams.overlap_min_dist_pt).  The temp input keeps the
    original basename — r2r embeds it as the diagram title."""
    workdir.mkdir(parents=True, exist_ok=True)
    sto = workdir / cons.name
    info = workdir / "check.info"
    lines = cons.read_text().splitlines()
    sto.write_text("\n".join(r2r_mod._with_dump_row(lines, info)) + "\n")
    r2r_mod.render(sto, workdir / "check.svg")
    _, points = r2r_mod._parse_layout(info)
    return len(r2r_mod._find_overlaps(points, 5.5))


@requires_tools
def test_overlap_fix_var_backbone_integration(tmp_path):
    """The cluster_3-shaped fixture: 9 overlapping letter pairs from a 17-col
    5' bulge — var_backbone_range straightens the bulge and clears them all."""
    cons = tmp_path / "c3.cons.sto"
    cons.write_text(_overlap_fixture_sto())
    diagram = tmp_path / "c3.svg"
    r2r_mod.render(cons, diagram)
    before = diagram.read_bytes()
    assert _count_overlaps(cons, tmp_path / "count") == 9  # fixture overlaps

    fix = r2r_mod._fix_letter_overlaps(cons, diagram, "c3",
                                       r2r_mod.R2RParams())
    assert fix == "var_backbone_range"
    assert diagram.read_bytes() != before  # diagram replaced

    text = cons.read_text()
    assert "#=GF R2R var_backbone_range Z Y" in text
    assert "#=GC R2R_LABEL" in text
    assert "dumpInfoFile" not in text  # no temp-render leakage
    lines = text.splitlines()
    si = next(i for i, l in enumerate(lines)
              if l.startswith("#=GC SS_cons"))
    assert lines[si + 1].startswith("#=GC R2R_LABEL")
    assert lines[si + 2] == "#=GF R2R var_backbone_range Z Y"

    assert _count_overlaps(cons, tmp_path / "verify") == 0


@requires_tools
def test_overlap_fix_place_explicit_fallback_integration(tmp_path):
    """Same fixture with Fix A gated out (vbr_min_bulge_cols=20 > the 17-col
    bulge): the place_explicit sweep from the last pre-bulge column clears the
    overlaps instead."""
    cons = tmp_path / "c3.cons.sto"
    cons.write_text(_overlap_fixture_sto())
    diagram = tmp_path / "c3.svg"
    r2r_mod.render(cons, diagram)
    params = r2r_mod.R2RParams(vbr_min_bulge_cols=20)
    fix = r2r_mod._fix_letter_overlaps(cons, diagram, "c3", params)
    assert fix == "place_explicit"
    assert "#=GF R2R place_explicit Y X 0 0 0 0 -14 0" in cons.read_text()
    assert _count_overlaps(cons, tmp_path / "verify") == 0


@requires_tools
def test_overlap_fix_clean_diagram_untouched(tmp_path):
    """A diagram without overlaps: the fix call is a no-op — None, the
    diagram byte-identical, the consensus untouched."""
    clean = (
        "# STOCKHOLM 1.0\n"
        "#=GC SS_cons            ..(((......)))..\n"
        "#=GC cov_SS_cons        ................\n"
        "#=GC conss              0000000000000000\n"
        "#=GC cons               AAGGGCAUAUUCCCAA\n"
        "s1                      AAGGGCAUAUUCCCAA\n"
        "//\n"
    )
    cons = tmp_path / "clean.cons.sto"
    cons.write_text(clean)
    diagram = tmp_path / "clean.svg"
    r2r_mod.render(cons, diagram)
    before = diagram.read_bytes()
    fix = r2r_mod._fix_letter_overlaps(cons, diagram, "clean",
                                       r2r_mod.R2RParams())
    assert fix is None
    assert diagram.read_bytes() == before
    assert cons.read_text() == clean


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