"""Tests for the one-page A4 summary sheet (stages/summary.py).

The stage is pure SVG post-processing, so everything here runs without the
external R2R/Infernal tools.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from graphclust2.stages.fonts import FONT_FAMILY, LEGACY_FONT_FAMILIES
from graphclust2.stages.r2r import R2RParams, build_legend
from graphclust2.stages.summary import build_summary_svg, run_summary_stage

# A4 portrait in postscript points; the sheet must use exactly this canvas.
A4_W, A4_H = 595.276, 841.89


def _diagram_svg(w: float, h: float, name_id: str = "text1000") -> str:
    """A minimal r2r-like diagram: root + one text glyph + one circle path."""
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" version="1.0" '
        f'width="{w}" height="{h}" id="svg2403" xml:space="preserve">\n'
        f'<text x="0" y="10" id="{name_id}">\n'
        f'  <tspan x="0" y="10" fill="#d90000" font-size="7.5">A</tspan>\n'
        "</text>\n"
        f'<path fill="#d90000" d="M {w - 10} {h - 10} '
        f'A 2.5,2.5 0 0,1 {w - 15},{h - 10}Z"/>\n'
        "</svg>\n"
    )


def _groups(text: str) -> dict[str, tuple[float, float, float]]:
    """``{id: (tx, ty, scale)}`` for every embedded structure group."""
    out = {}
    for m in re.finditer(
        r'<g id="([^"]+)" transform="translate\(([-\d.]+) ([-\d.]+)\) '
        r'scale\(([-\d.]+)\)">',
        text,
    ):
        out[m.group(1)] = (float(m.group(2)), float(m.group(3)),
                           float(m.group(4)))
    return out


def _sheet(tmp_path: Path, diagrams, **kw) -> str:
    out = build_summary_svg(diagrams, tmp_path / "summary.svg", **kw)
    text = out.read_text()
    ET.fromstring(text)  # well-formed XML
    return text


def _write_diagrams(tmp_path: Path, n: int, w: float = 100.0,
                    h: float = 80.0) -> list[tuple[str, Path]]:
    diagrams = []
    for i in range(1, n + 1):
        p = tmp_path / f"c{i}.svg"
        p.write_text(_diagram_svg(w, h))
        diagrams.append((f"cluster_{i}", p))
    return diagrams


# --------------------------------------------------------------------- layout


def test_sheet_is_a4_portrait_with_title_and_legend(tmp_path):
    text = _sheet(tmp_path, _write_diagrams(tmp_path, 3),
                  title="Test — 3 final cluster(s)")
    root = text[:text.index(">")]
    assert f'width="{A4_W}"' in root and f'height="{A4_H}"' in root
    # title kept, non-ASCII (em dash) entity-encoded => pure-ASCII file
    assert "Test &#8212; 3 final cluster(s)" in text
    assert text.isascii()
    # the single shared legend sits at the bottom of the sheet
    legend_at = text.index('id="graphclust2-legend"')
    ty = float(re.search(r'transform="translate\([-\d.]+ ([-\d.]+)\)',
                         text[legend_at:]).group(1))
    assert ty > A4_H / 2
    # legend carries every channel, same as the per-diagram legend
    for color in ("#d90000", "#807b88", "#ffffff",
                  "#ffd8d8", "#c8d8fa", "#d7efc5"):
        assert color in text[legend_at:]


def test_ids_namespaced_per_structure(tmp_path):
    text = _sheet(tmp_path, _write_diagrams(tmp_path, 2))
    ids = re.findall(r'\bid="([^"]+)"', text)
    assert len(ids) == len(set(ids)), "duplicate ids across structures"
    # the embedded r2r ids are prefixed with the structure name
    assert 'id="cluster_1-text1000"' in text
    assert 'id="cluster_2-text1000"' in text


def test_no_upscale_small_structure_keeps_native_size(tmp_path):
    text = _sheet(tmp_path, _write_diagrams(tmp_path, 1))
    tx, ty, s = _groups(text)["cluster_1"]
    assert s == 1.0  # 100x80 fits an A4 cell at native letter size
    assert tx > 0 and ty > 0


def test_wide_structure_gets_full_width_row(tmp_path):
    diagrams = _write_diagrams(tmp_path, 1, w=100.0, h=80.0)
    wide = tmp_path / "wide.svg"
    wide.write_text(_diagram_svg(1000.0, 100.0))
    diagrams.append(("cluster_wide", wide))
    text = _sheet(tmp_path, diagrams)
    groups = _groups(text)
    s_wide = groups["cluster_wide"][2]
    s_small = groups["cluster_1"][2]
    assert s_wide < 1.0  # scaled down to fit the sheet width
    assert s_wide < s_small  # and smaller than a native-size grid member
    # the wide row spans (nearly) the full sheet width
    tx, ty, s = groups["cluster_wide"]
    assert tx + 1000.0 * s > A4_W - 40


def test_legend_is_the_shared_r2r_legend(tmp_path):
    """Single source of truth: the sheet's legend is the very block
    graphclust2.stages.r2r.build_legend produces (same elements)."""
    text = _sheet(tmp_path, _write_diagrams(tmp_path, 2))
    block, _, _ = build_legend(R2RParams())
    inner = block[block.index(">", block.index("<g")) + 1:block.rindex("</g>")]
    assert inner in text  # element-for-element identical to the r2r legend


# ------------------------------------------------------------------- errors


def test_empty_diagram_list_raises(tmp_path):
    with pytest.raises(ValueError):
        build_summary_svg([], tmp_path / "s.svg")


def test_non_svg_input_raises(tmp_path):
    bad = tmp_path / "diagram.pdf"
    bad.write_bytes(b"%PDF-1.4\n")
    with pytest.raises(ValueError):
        build_summary_svg([("c1", bad)], tmp_path / "s.svg")


# ------------------------------------------------------------- stage wrapper


def test_stage_marker_short_circuits_and_force_redoes(tmp_path):
    diagrams = _write_diagrams(tmp_path, 2)
    out = tmp_path / "summary"
    sheet = run_summary_stage(diagrams, out, title="t")
    assert sheet is not None and sheet.exists()
    assert (out / ".summary.done").exists()
    mtime = sheet.stat().st_mtime_ns
    again = run_summary_stage(diagrams, out, title="t")
    assert again == sheet and sheet.stat().st_mtime_ns == mtime  # skipped
    forced = run_summary_stage(diagrams, out, title="t", force=True)
    assert forced == sheet and forced.exists()


def test_stage_without_diagrams_is_noop(tmp_path):
    assert run_summary_stage([], tmp_path / "summary") is None
    assert not (tmp_path / "summary").exists()


# ------------------------------------------------------------- font portability


@pytest.mark.parametrize("legacy", LEGACY_FONT_FAMILIES)
def test_summary_sheet_uses_portable_font(tmp_path, legacy):
    # an r2r-style diagram still hardcoding a legacy family: chrome and
    # embedded body must both name the portable stack
    p = tmp_path / "cluster_1.svg"
    p.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="40" height="40">'
        '<text x="0" y="8" id="text1000"><tspan x="0" y="8" '
        f'font-family="{legacy}" font-size="12">'
        "cluster_1.cons</tspan></text>"
        '<path fill="#d90000" d="M 10 10 L 20,20L 20,30Z"/>'
        "</svg>"
    )
    out = build_summary_svg([("cluster_1", p)], tmp_path / "summary.svg",
                            title="demo run")
    text = out.read_text()
    for fam in LEGACY_FONT_FAMILIES:
        assert f'font-family="{fam}"' not in text
    assert f'font-family="{FONT_FAMILY}"' in text
    ET.fromstring(text)