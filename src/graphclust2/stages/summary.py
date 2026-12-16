"""One-page A4 summary sheet combining every cluster's R2R diagram.

The pipeline's final step (after the relatedness network): the per-cluster
consensus SVGs are embedded — structure bodies inlined, ids namespaced, each
fit-scaled into a grid — onto a single A4-portrait sheet with one shared
legend (the same block :func:`graphclust2.stages.r2r.add_legend` appends to
individual diagrams, so the sheet explains them exactly).

Pure SVG post-processing: no external tools, no external references — the
result is one self-contained SVG that opens in any vector editor (the sheet,
its structures and the legend are separate groups, ready to rearrange).
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Sequence

from ..utils import ensure_dir, log
from .fonts import FONT_FAMILY, retarget_fonts
from .r2r import R2RParams, build_legend

__all__ = [
    "build_summary_svg",
    "run_summary_stage",
]

_DONE_MARKER = ".summary.done"
_SHEET_NAME = "summary.svg"

# A4 portrait in postscript points (210 x 297 mm); everything on the sheet is
# laid out in these user units.
_A4_W = 595.276
_A4_H = 841.89
_MARGIN = 24.0
_TITLE_FONT = 13.0
_TITLE_GAP = 26.0    # title baseline -> top of the structure area
_LEGEND_GAP = 14.0   # bottom of the structure area -> top of the legend
_ROW_GAP = 8.0       # vertical gap between stacked rows
_WIDE_ASPECT = 4.0   # structures at least this wide get a full-width row
_GRID_COLS = 3       # grid columns (4 when more than 9 structures are left)

_LEGEND_ID = "graphclust2-legend"  # must match the r2r legend block's id

# <text>/<tspan> carry their position in x=/y= attributes; path geometry lives
# in the d= attribute (M/L pairs and arc endpoints).
_TAG_RE = re.compile(r"<(?:text|tspan)\b[^>]*>")
_ATTR_RE = re.compile(r'\b([xy])="([-\d.]+)"')
_D_RE = re.compile(r'\bd="([^"]+)"')
_ML_RE = re.compile(r"[ML]\s*([-\d.]+)[,\s]+([-\d.]+)")
_ARC_RE = re.compile(r"A\s*((?:[-\d.,\s])+?)(?=\s*[A-Za-z]|\s*$)")
_NUM_RE = re.compile(r"[-\d.]+")
_ID_RE = re.compile(r'\bid="([^"]+)"')


def _num(x: float) -> str:
    """Format a coordinate like r2r does: <=4 decimals, trailing zeros gone."""
    s = f"{x:.4f}".rstrip("0").rstrip(".")
    return s if s else "0"


def _esc(s: str) -> str:
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    # keep SVG files pure ASCII (like the legend labels): non-ASCII chars
    # become XML numeric entities, e.g. em dash -> &#8212;
    return "".join(
        c if ord(c) < 128 else f"&#{ord(c)};" for c in s
    )


def _structure_body(svg_text: str) -> str:
    """The diagram's own content: everything between the ``<svg>`` root tag
    and the closing tag, minus the appended legend (the sheet carries a single
    shared legend of its own).  The stats caption — inserted *below* the title
    — stays in the body, so the sheet inherits it.  The caption stage wraps
    the r2r content (structure + legend) in a shift group; cutting before the
    legend can leave that group open, so any dangling ``<g>`` is closed here.
    """
    root = re.search(r"<svg\b[^>]*>", svg_text, re.DOTALL)
    if root is None:
        raise ValueError("not an SVG document: no <svg> root")
    start = root.end()
    legend_at = svg_text.find(f'<g id="{_LEGEND_ID}"')
    end = svg_text.rindex("</svg>")
    if 0 <= legend_at < end:
        end = legend_at
    body = svg_text[start:end]
    # portability: the diagram may still carry r2r's hardcoded Vera family
    # (e.g. a --no-captions run skips the captions-stage retarget); swap it
    # here too so the sheet never names a font editors may not list.
    body, _ = retarget_fonts(body)
    opens = len(re.findall(r"<g\b", body))
    closes = len(re.findall(r"</g>", body))
    if opens > closes:
        body += "\n" + "</g>\n" * (opens - closes)
    return body


def _body_bbox(body: str) -> tuple[float, float, float, float]:
    """(x0, y0, x1, y1) of the body's drawn content, from text/tspan x,y and
    path M/L pairs + arc endpoints.  Used to fit-scale each structure into
    its cell; a few units of slack are irrelevant at poster scale."""
    xs: list[float] = []
    ys: list[float] = []
    for tag in _TAG_RE.finditer(body):
        for axis, val in _ATTR_RE.findall(tag.group(0)):
            (xs if axis == "x" else ys).append(float(val))
    for d in _D_RE.findall(body):
        for xm, ym in _ML_RE.findall(d):
            xs.append(float(xm))
            ys.append(float(ym))
        for seg in _ARC_RE.findall(d):
            nums = _NUM_RE.findall(seg)
            if len(nums) >= 2:
                xs.append(float(nums[-2]))
                ys.append(float(nums[-1]))
    if not xs or not ys:
        return 0.0, 0.0, 0.0, 0.0
    return min(xs), min(ys), max(xs), max(ys)


def build_summary_svg(
    diagrams: Sequence[tuple[str, Path | str]],
    out_path: Path | str,
    params: R2RParams | None = None,
    title: str = "",
) -> Path:
    """Combine ``diagrams`` (``(name, svg_path)`` pairs) into one A4-portrait
    sheet at ``out_path`` and return it.

    Layout: title top-left; structures with an aspect ratio >= 4 (long linear
    RNAs) get dedicated full-width rows; the rest fill a uniform grid below,
    each fit-scaled (never upscaled past 1, so structures that fit keep r2r's
    native letter size) and centred in its cell; the shared legend sits at the
    bottom.  Every structure is an inline ``<g id="<name>">`` group with its
    inner element ids namespaced (``<name>-…``) to avoid duplicate ids across
    the embedded documents; the sheet is self-contained (no external refs).
    """
    params = params or R2RParams()
    if not diagrams:
        raise ValueError("build_summary_svg: no diagrams to combine")

    parsed: list[tuple[str, str, float, float, float, float]] = []
    for name, path in diagrams:
        body = _structure_body(Path(path).read_text())
        # namespace the embedded document's ids (r2r numbers them per file,
        # so text1000 & co. would collide across structures)
        body = _ID_RE.sub(lambda m: f'id="{name}-{m.group(1)}"', body)
        x0, y0, x1, y1 = _body_bbox(body)
        w, h = max(x1 - x0, 1e-6), max(y1 - y0, 1e-6)
        parsed.append((name, body, x0, y0, w, h))

    # measure the shared legend first (its height fixes the layout), then
    # build it once more at its final bottom-of-sheet position
    _, legend_h, _legend_w = build_legend(params)
    area_top = _MARGIN + _TITLE_GAP
    legend_top = _A4_H - _MARGIN - legend_h
    area_bottom = legend_top - _LEGEND_GAP
    if area_bottom <= area_top:
        raise ValueError("build_summary_svg: A4 sheet too small for legend")
    area_w = _A4_W - 2 * _MARGIN
    legend, _, _ = build_legend(params, _MARGIN, legend_top)

    placed: list[tuple[str, str, float, float, float]] = []
    y = area_top
    wide = [i for i, p in enumerate(parsed) if p[4] / p[5] >= _WIDE_ASPECT]
    rest = [i for i in range(len(parsed)) if i not in wide]

    # full-width rows for very wide (linear) structures, in input order
    for i in wide:
        name, body, x0, y0, w, h = parsed[i]
        s = min(1.0, area_w / w)
        placed.append((name, body,
                       _MARGIN + (area_w - w * s) / 2 - x0 * s,
                       y - y0 * s, s))
        y += h * s + _ROW_GAP

    # uniform grid for everything else
    if rest:
        cols = _GRID_COLS if len(rest) <= 9 else 4
        rows = math.ceil(len(rest) / cols)
        cell_w = area_w / cols
        cell_h = (area_bottom - y - (rows - 1) * _ROW_GAP) / rows
        for k, i in enumerate(rest):
            name, body, x0, y0, w, h = parsed[i]
            row, col = divmod(k, cols)
            s = min(1.0, cell_w / w, cell_h / h)
            cx = _MARGIN + col * cell_w + (cell_w - w * s) / 2
            cy = (y + row * (cell_h + _ROW_GAP) + (cell_h - h * s) / 2)
            placed.append((name, body, cx - x0 * s, cy - y0 * s, s))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" version="1.0" '
        f'width="{_num(_A4_W)}" height="{_num(_A4_H)}" '
        f'viewBox="0 0 {_num(_A4_W)} {_num(_A4_H)}">',
        # white sheet background so the page reads as a document/print
        f'<rect x="0" y="0" width="{_num(_A4_W)}" height="{_num(_A4_H)}" '
        f'fill="#ffffff"/>',
    ]
    if title:
        parts.append(
            f'<text x="{_num(_MARGIN)}" y="{_num(_MARGIN + 11)}" '
            f'fill="#000000" font-family="{FONT_FAMILY}" '
            f'font-size="{_num(_TITLE_FONT)}">{_esc(title)}</text>'
        )
    for name, body, tx, ty, s in placed:
        parts.append(
            f'<g id="{_esc(name)}" '
            f'transform="translate({_num(tx)} {_num(ty)}) '
            f'scale({_num(s)})">\n{body}\n</g>'
        )
    parts.append(legend)
    parts.append("</svg>")
    out_path = Path(out_path)
    out_path.write_text("\n".join(parts) + "\n")
    log.debug("summary sheet %s: %d structure(s), legend %.1f pt tall",
              out_path.name, len(placed), legend_h)
    return out_path


def run_summary_stage(
    diagrams: Sequence[tuple[str, Path | str]],
    outdir: Path | str,
    params: R2RParams | None = None,
    *,
    title: str = "",
    force: bool = False,
) -> Path | None:
    """Write ``outdir/summary.svg`` combining ``diagrams``.  A
    ``.summary.done`` marker short-circuits a completed sheet (``force=True``
    to redo).  With no diagrams the stage is a no-op (returns ``None``)."""
    if not diagrams:
        log.info("summary: no cluster diagrams — skipping summary sheet")
        return None
    outdir = ensure_dir(Path(outdir))
    marker = outdir / _DONE_MARKER
    sheet = outdir / _SHEET_NAME
    if marker.exists() and sheet.exists() and not force:
        log.info("summary sheet %s exists — skipping (use force=True to "
                 "redo)", sheet)
        return sheet
    build_summary_svg(diagrams, sheet, params, title=title)
    marker.write_text(f"structures={len(diagrams)}\n")
    log.info("summary sheet: %d structure(s) -> %s", len(diagrams), sheet)
    return sheet