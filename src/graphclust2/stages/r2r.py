"""R2R consensus-structure diagrams — one SVG per final cluster.

This is the **new** feature added on top of the GraphClust-2 recreation (it is
*not* part of the original Galaxy workflow, which instead shipped a wasteful
"top-5 RNAs" consensus via the now-removed ``alignTopResults``).  For every
final cluster produced by the collection stage we build the *complete*
alignment of **all** cluster members — including those recruited later by
cmsearch — and render an aesthetic consensus diagram with R2R (Weinberg &
Breaker, BMC Bioinformatics 2011, doi:10.1186/1471-2105-12-3).

Three external tools are wrapped, in order, per cluster:

1. :func:`build_alignment` — ``cmalign <cm> <members.fa>`` aligns every member
   sequence to the cluster's covariance model and emits a Stockholm alignment
   carrying the model's ``#=GC SS_cons`` (plus ``#=GC RF`` / ``#=GR … PP``).
   This is the same alignment cmsearch used when it recruited the members, so
   the diagram is consistent with collection.

   *Divergence from the plan's "cmfetch ``#=GC SS_cons``":* ``cmfetch`` has no
   ``SS_cons`` key for the GraphClust ``cmbuild`` CMs (they carry no annotation
   headers — no AK/DS/RF/CC lines — so ``cmfetch <cm> SS_cons`` reports
   "CM SS_cons not found").  ``cmalign`` supplies the consensus structure and
   the full member alignment in one step, so it supersedes cmfetch here.

   cmfinder tiles long motif alignments into column-range blocks; ``cmalign``
   re-emits them the same way (several ragged blocks).  ``_untile_stockholm``
   merges those blocks column-wise back into the single rectangle R2R needs.

2. :func:`compute_consensus` — ``r2r --GSC-weighted-consensus`` infers
   GSC-weighted (Infernal Gerstein-Sonnhammer-Chothia) per-column conservation
   and base-pair covariation, rewriting the alignment with ``#=GC cons`` /
   ``#=GC conss`` / ``#=GC cov_SS_cons`` / ``#=GC col_entropy_*`` and
   ``#=GF NUM_COV`` / ``#=GF WEIGHT_MAP`` / ``#=GF USED_GSC`` annotations.

3. :func:`render` — ``r2r <cons.sto> <out.svg>`` draws the consensus diagram;
   the output extension (``.svg`` / ``.pdf``) selects the format.

Member FASTA: the collection stage already writes ``<idx>.cluster.all.fa`` —
the *complete* member set of final cluster ``<idx>`` (all merged candidates'
hits, ``+`` strand, RNA alphabet).  Point ``member_fasta`` at it.

A final cluster may merge several candidate clusters (the ``MODELS`` count in
``<idx>.cluster.stats``); merged motifs are >0.66-overlap homologs, so aligning
all members to a single source CM (the candidate contributing the most hits) is
sound.  Resolving *which* CM that is, and extracting the member FASTA, is
Phase-7 pipeline glue — this stage takes them as explicit inputs.

Robustness: a single misbehaving cluster is recorded (``ok=False`` + the error)
and never aborts the batch (:func:`run_r2r_stage`).  Completed clusters are
skipped on rerun via a ``<name>.r2r.done`` marker (``force=True`` to redo).
"""

from __future__ import annotations

import re
import shutil
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from ..utils import ensure_dir, log, run_cmd
from .fonts import FONT_FAMILY

# Stockholm data-row patterns: GR/GC annotations first (their name field would
# otherwise be swallowed by the generic sequence-row pattern).
_GR_ROW_RE = re.compile(r"^(#=GR\s+\S+\s+\S+\s+)(\S.*)$")
_GC_ROW_RE = re.compile(r"^(#=GC\s+\S+\s+)(\S.*)$")
_SEQ_ROW_RE = re.compile(r"^(\S+\s+)(\S.*)$")

__all__ = [
    "R2RParams",
    "R2RClusterSpec",
    "R2RClusterResult",
    "R2RStageResult",
    "build_alignment",
    "compute_consensus",
    "render",
    "add_legend",
    "build_legend",
    "run_r2r_for_cluster",
    "run_r2r_stage",
]

_DONE_MARKER = ".r2r.done"


# ---------------------------------------------------------------------------
# parameters & results
# ---------------------------------------------------------------------------


def _fmt(x: float) -> str:
    """Format a threshold the way r2r expects: plain decimal, no scientific
    notation, integers without a decimal point (``0.97`` -> ``"0.97"``)."""
    x = float(x)
    if x == int(x) and abs(x) < 1e16:
        return str(int(x))
    s = f"{x:.10f}".rstrip("0").rstrip(".")
    return s if s else "0"


@dataclass
class R2RParams:
    """R2R + cmalign invocation parameters.

    Defaults are the R2R manual's recommended command (Section 4.1, identical
    to the bioconda r2r test): 3 nucleotide-identity levels at 97/90/75%
    weighted conservation, 4 presence levels at 97/90/75/50%, and a 10%
    tolerance for non-canonical base pairs in a paired column.
    """

    # r2r --GSC-weighted-consensus: identity-levels (N followed by N decreasing
    # thresholds) and present-levels (N followed by N decreasing thresholds).
    identity_thresholds: tuple[float, ...] = (0.97, 0.9, 0.75)
    present_thresholds: tuple[float, ...] = (0.97, 0.9, 0.75, 0.5)
    max_non_canon: float = 0.1

    # cmalign: the GraphClust CMs are local models, so local (default) is used
    # unless global_aln.  ``noprob`` drops the ``#=GR … PP`` posterior lines,
    # ``matchonly`` keeps only match columns.
    global_aln: bool = False
    noprob: bool = False
    matchonly: bool = False

    # output: "svg" or "pdf" (the extension picks r2r's output backend);
    # make_png additionally rasterises with rsvg-convert when available.
    output_format: str = "svg"
    disable_usage_warning: bool = True
    make_png: bool = False

    # append a pipeline-generated colour legend to each rendered SVG (see
    # :func:`add_legend`); the legend's levels/thresholds are derived from
    # identity_thresholds / present_thresholds above.  SVG output only.
    add_legend: bool = False

    # When r2r's renderer refuses a consensus because deleting a non-conserved
    # column would break a conserved pair (the manual's "Common error: 'One or
    # more pairs is getting broken…'"), insert its own recommended drawing
    # parameter ``#=GF R2R SetDrawingParam autoBreakPairs true`` into the
    # consensus Stockholm and retry the render once.
    auto_break_pairs_retry: bool = True

    def consensus_args(self) -> list[str]:
        """The positional argv tail of ``r2r --GSC-weighted-consensus``:
        ``<N_id> <id thresholds…> <N_pres> <pres thresholds…> <max_non_canon>``.
        """
        args = [str(len(self.identity_thresholds))]
        args += [_fmt(t) for t in self.identity_thresholds]
        args.append(str(len(self.present_thresholds)))
        args += [_fmt(t) for t in self.present_thresholds]
        args.append(_fmt(self.max_non_canon))
        return args


@dataclass
class R2RClusterSpec:
    """One final cluster to diagram: its source CM, its complete member FASTA
    (e.g. the collection stage's ``<idx>.cluster.all.fa``) and an output name."""

    cm: Path
    member_fasta: Path
    name: str


@dataclass
class R2RClusterResult:
    name: str
    outdir: Path
    alignment: Path | None      # <name>.aln.sto  (cmalign)
    consensus: Path | None      # <name>.cons.sto (r2r --GSC-weighted-consensus)
    diagram: Path | None        # <name>.svg / .pdf
    png: Path | None            # <name>.png (only if make_png + converter)
    n_members: int
    ok: bool
    error: str | None = None


@dataclass
class R2RStageResult:
    outdir: Path
    results: list[R2RClusterResult] = field(default_factory=list)

    @property
    def n_ok(self) -> int:
        return sum(1 for r in self.results if r.ok)

    @property
    def n_failed(self) -> int:
        return sum(1 for r in self.results if not r.ok)


# ---------------------------------------------------------------------------
# the three wrapped steps
# ---------------------------------------------------------------------------


def _count_fasta_records(path: Path) -> int:
    if not path.exists():
        return 0
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def build_alignment(
    cm: Path | str,
    member_fasta: Path | str,
    out_sto: Path | str,
    params: R2RParams | None = None,
) -> Path:
    """``cmalign <cm> <members.fa> -o <out.sto>`` — complete alignment of every
    member against the covariance model, with the model's ``#=GC SS_cons``.

    cmalign writes a per-sequence score summary to stdout; it is captured for
    the log.  Raises :class:`RuntimeError` if cmalign fails.
    """
    params = params or R2RParams()
    cm, member_fasta, out_sto = Path(cm), Path(member_fasta), Path(out_sto)
    ensure_dir(out_sto.parent)

    cmd = ["cmalign"]
    if params.global_aln:
        cmd.append("-g")
    if params.noprob:
        cmd.append("--noprob")
    if params.matchonly:
        cmd.append("--matchonly")
    cmd += ["-o", str(out_sto), str(cm), str(member_fasta)]

    result = run_cmd(cmd, capture=True)
    if result.stderr:
        log.debug("cmalign stderr: %s", result.stderr)
    log.debug("cmalign summary:\n%s", result.stdout)
    log.info("cmalign: %d member(s) -> %s", _count_fasta_records(member_fasta),
             out_sto.name)
    return out_sto


def _untile_stockholm(aln_sto: Path) -> int:
    """Merge the column tiles of one alignment into a single block.

    cmfinder writes its output alignments as consecutive column-range *tiles*
    (blank-line-separated blocks repeating every sequence; long motifs are
    tiled at ~50 columns), and ``cmalign`` re-emits such an alignment the same
    way — several blocks of differing width holding the same sequences in the
    same order.  R2R's renderer rejects that ragged input ("The length of the
    alignment is inconsistent"), and so would any consumer expecting one
    rectangle.

    When the blocks agree on their row structure (same number of rows, same
    sequence names / annotation keys per row) but differ in width, merge them
    column-wise: row *i* of every block is the *same* alignment columns'
    continuation, so the payloads concatenate.  ``#=GS``/``#=GF`` header lines
    are kept once.  Files that are already single-block — or whose blocks do
    not agree on row structure — are left untouched.

    Returns the number of blocks merged (1 = no merge happened).
    """
    lines = aln_sto.read_text().splitlines()

    header: list[str] = []
    blocks: list[list[tuple[str, str]]] = []
    cur: list[tuple[str, str]] = []
    for line in lines:
        stripped = line.strip()
        if stripped == "//":
            if cur:
                blocks.append(cur)
                cur = []
            continue
        if not stripped:
            if cur:
                blocks.append(cur)
                cur = []
            continue
        if not cur and line.startswith("#") and not line.startswith(("#=GC", "#=GR")):
            header.append(line)  # #=GS / #=GF / STOCKHOLM banner
            continue
        row = None
        for rx in (_GR_ROW_RE, _GC_ROW_RE, _SEQ_ROW_RE):
            m = rx.match(line)
            if m:
                # keep the raw prefix (name + its padding); payloads are
                # column-aligned and concatenate without separators
                row = (m.group(1), m.group(2).rstrip())
                break
        if row is None:
            return 1  # unparseable data row — leave the file alone
        cur.append(row)
    if cur:
        blocks.append(cur)

    if len(blocks) <= 1:
        return 1
    widths = {
        sum(len(payload) for _, payload in block) for block in blocks
    }
    if len(widths) <= 1:
        return 1  # equal widths: not the ragged-tile case; leave alone

    n_rows = len(blocks[0])
    if any(len(b) != n_rows for b in blocks):
        log.warning("r2r: %s has %d blocks with differing row counts — not "
                    "merging", aln_sto.name, len(blocks))
        return 1

    merged: list[str] = list(header)
    for i in range(n_rows):
        prefix = blocks[0][i][0]
        payloads = [b[i][1] for b in blocks]
        # row keys must agree (sequence name / annotation key), spacing aside
        norms = {" ".join(b[i][0].split()) for b in blocks}
        if len(norms) != 1:
            log.warning("r2r: %s block row structures differ — not merging",
                        aln_sto.name)
            return 1
        merged.append(prefix + "".join(payloads))
    merged.append("//")
    aln_sto.write_text("\n".join(merged) + "\n")
    return len(blocks)


def compute_consensus(
    aln_sto: Path | str,
    out_sto: Path | str,
    params: R2RParams | None = None,
) -> Path:
    """``r2r --GSC-weighted-consensus <aln.sto> <out.sto> <levels> <max>`` —
    GSC-weighted conservation + covariation annotations appended to the
    alignment.  Raises :class:`RuntimeError` on failure.
    """
    params = params or R2RParams()
    aln_sto, out_sto = Path(aln_sto), Path(out_sto)
    ensure_dir(out_sto.parent)

    # NB: unlike render(), consensus mode never prints the usage warning, and
    # its parser requires --GSC-weighted-consensus as the first token; the
    # flag (a no-op here) stays trailing for consistency with the original
    # bioconda-tested invocation.
    cmd = ["r2r", "--GSC-weighted-consensus", str(aln_sto), str(out_sto)]
    cmd += params.consensus_args()
    if params.disable_usage_warning:
        cmd.append("--disable-usage-warning")

    result = run_cmd(cmd, capture=True)
    if result.stderr:
        log.debug("r2r consensus stderr: %s", result.stderr)
    log.info("r2r consensus: %s -> %s", aln_sto.name, out_sto.name)
    return out_sto


def render(
    cons_sto: Path | str,
    out_path: Path | str,
    params: R2RParams | None = None,
) -> Path:
    """``r2r <cons.sto> <out.svg|out.pdf>`` — draw the consensus diagram.  The
    output extension selects the format.  Raises :class:`RuntimeError` on
    failure.
    """
    params = params or R2RParams()
    cons_sto, out_path = Path(cons_sto), Path(out_path)
    ensure_dir(out_path.parent)

    # NB: --disable-usage-warning must come BEFORE the positional args —
    # r2r's parser stops reading options at the first positional, so a
    # trailing flag is silently ignored and the disclaimer text gets
    # embedded into the rendered diagram.
    cmd = ["r2r"]
    if params.disable_usage_warning:
        cmd.append("--disable-usage-warning")
    cmd += [str(cons_sto), str(out_path)]

    result = run_cmd(cmd, capture=True)
    if result.stderr:
        log.debug("r2r render stderr: %s", result.stderr)
    log.info("r2r render: %s -> %s", cons_sto.name, out_path.name)
    return out_path


_AUTO_BREAK_PAIRS_GF = "#=GF R2R SetDrawingParam autoBreakPairs true"
_BROKEN_PAIRS_MARKERS = ("getting broken", "autoBreakPairs")


def _enable_auto_break_pairs(cons_sto: Path) -> None:
    """Insert R2R's recommended recovery drawing parameter into a consensus
    Stockholm file.

    R2R's renderer fails with "One or more pairs is getting broken by one side
    getting deleted" when a column holding one half of a conserved pair falls
    below the conservation thresholds; its own error message (and manual
    tutorial) recommends ``#=GF R2R SetDrawingParam autoBreakPairs true``.
    The line is a plain ``#=GF`` annotation, inserted before the first
    sequence line (Stockholm allows ``#=GF`` anywhere among annotations).
    """
    lines = cons_sto.read_text().splitlines()
    insert_at = next(
        (i for i, line in enumerate(lines) if line and not line.startswith("#")),
        len(lines),
    )
    lines.insert(insert_at, _AUTO_BREAK_PAIRS_GF)
    cons_sto.write_text("\n".join(lines) + "\n")


def _make_png(svg: Path) -> Path | None:
    """Best-effort SVG -> PNG via rsvg-convert; ``None`` if no converter is on
    PATH (PNG output is optional)."""
    converter = shutil.which("rsvg-convert")
    if converter is None:
        log.warning("make_png=True but no 'rsvg-convert' on PATH — skipping PNG "
                    "for %s", svg.name)
        return None
    png = svg.with_suffix(".png")
    run_cmd([converter, "-o", str(png), str(svg)])
    return png


# ---------------------------------------------------------------------------
# optional colour legend (SVG post-processing, R2RParams.add_legend)
# ---------------------------------------------------------------------------

# R2R itself has no legend output (its manual ships a separate hand-imported
# piece of artwork, generic-annotations/generic-annotations.svg).  The
# constants below replicate the primitives R2R actually renders, verified
# empirically against the MqsRNA cluster diagrams (253 presence circles, 570
# identity letters and 111 pair-shading boxes across 8 clusters — zero
# geometry variation) and against the R2R 1.0.7 manual's default drawing
# parameters:
#
#   * identity letters, conservation levels 1/2/3 (weighted-identity
#     thresholds, default 97/90/75%)  -> #d90000 / #000000 / #807b88
#   * presence circles at variable columns, levels 1/2/3/4 (weighted-presence
#     thresholds, default 97/90/75/50%)  -> red / black / gray / white;
#     circle = two-arc path, radius 2.5575, stroke #000000 at width 0.72
#   * pair-shading boxes behind base pairs, cov_SS_cons 0/1/2  -> pink /
#     blue / green (manual defaults rgb:255,216,216 / rgb:200,216,255 /
#     rgb:215,239,197 = no mutations observed / compatible / covariation)
_LEGEND_FONT = FONT_FAMILY  # portable successor of r2r's own Vera Sans
_LEGEND_FONT_SIZE = 7.5  # the structures' own nucleotide-letter font size
_LEVEL_COLORS = ("#d90000", "#000000", "#807b88", "#ffffff")
_CIRCLE_RADIUS = 2.5575
_CIRCLE_STROKE_WIDTH = 0.72
_BOX_WIDTH = 18.075  # R2R's covariation box for a horizontal pair
_BOX_HEIGHT = 5.385
_COV_COLORS = ("#ffd8d8", "#c8d8fa", "#d7efc5")
_COV_LABELS = ("no mutations observed", "compatible mutations", "covariation")
_LEGEND_ID = "graphclust2-legend"
_LINE_HEIGHT = 11.5
_CHAR_WIDTH = 0.52  # rough Arial/Liberation Sans advance width, in em
_LEGEND_MARGIN = 4.0
_LEGEND_GAP = 10.0  # clear space between the structure and the legend


def _legend_num(x: float) -> str:
    """Format a coordinate the way r2r does: at most 4 decimals, trailing
    zeros stripped."""
    s = f"{x:.4f}".rstrip("0").rstrip(".")
    return s if s else "0"


def _legend_pct(t: float) -> str:
    """A conservation threshold like 0.97 -> the XML label ``&#8805;97%``
    (≥97%); numeric entity so the file stays pure ASCII like r2r's own."""
    return f"&#8805;{t * 100:g}%"


def _build_legend_svg(params: R2RParams) -> tuple[list[str], float, float]:
    """Lay out the legend fragment; returns ``(elements, height, width)``.

    The elements live in legend-local coordinates (the caller translates the
    wrapping ``<g>`` into place).  Three sections — identity letters,
    presence circles, pair-shading boxes — each with a header line; the
    covariation items stack vertically to stay readable.  Every symbol
    replicates the corresponding R2R primitive (letters at the structure's
    font and level colours, circles at R2R's radius/stroke, boxes at R2R's
    dimensions and fills) and every piece of text uses
    ``_LEGEND_FONT_SIZE``, so the whole block can be restyled uniformly in a
    vector editor afterwards.
    """
    els: list[str] = []

    def txt(x: float, y: float, s: str, fill: str = "#000000") -> None:
        els.append(
            f'<text x="{_legend_num(x)}" y="{_legend_num(y)}" '
            f'fill="{fill}">{s}</text>'
        )

    def text_w(s: str) -> float:
        # measure the *rendered* width: numeric character references like
        # &#8805; (>=) are one glyph, not six characters
        display = re.sub(r"&#[0-9]+;", "x", s)
        return len(display) * _CHAR_WIDTH * _LEGEND_FONT_SIZE

    max_w = 0.0
    y = _LINE_HEIGHT

    # -- section 1: nucleotide identity (the coloured letters) ------------
    header = "Sequence identity (weighted conservation)"
    txt(0.0, y, header)
    max_w = max(max_w, text_w(header))
    y += _LINE_HEIGHT
    x = 6.0
    for i, t in enumerate(params.identity_thresholds):
        color = _LEVEL_COLORS[i % len(_LEVEL_COLORS)]
        letter = "AUGC"[i % 4]
        txt(x, y, letter, fill=color)
        x += 0.75 * _LEGEND_FONT_SIZE + 2.0  # uppercase advance + gap
        lbl = _legend_pct(t)
        txt(x, y, lbl)
        x += text_w(lbl) + 9.0
    max_w = max(max_w, x)
    y += _LINE_HEIGHT + 3.0

    # -- section 2: nucleotide presence (circles at variable columns) -----
    header = "Nucleotide presence at variable columns"
    txt(0.0, y, header)
    max_w = max(max_w, text_w(header))
    y += _LINE_HEIGHT
    x = 6.0
    r = _CIRCLE_RADIUS
    for i, t in enumerate(params.present_thresholds):
        color = _LEVEL_COLORS[i % len(_LEVEL_COLORS)]
        cx = x + r
        cy = y - 2.6  # optical centre of the letters on this baseline
        els.append(
            f'<path fill="{color}" stroke="#000000" '
            f'stroke-width="{_CIRCLE_STROKE_WIDTH}" stroke-linecap="butt" '
            f'stroke-linejoin="miter" '
            f'd="M {_legend_num(cx + r)} {_legend_num(cy)} '
            f'A {_legend_num(r)},{_legend_num(r)} 0 0,1 '
            f'{_legend_num(cx - r)},{_legend_num(cy)}'
            f'A {_legend_num(r)},{_legend_num(r)} 0 0,1 '
            f'{_legend_num(cx + r)},{_legend_num(cy)}Z"/>'
        )
        x = cx + r
        lbl = _legend_pct(t)
        txt(x + 2.0, y, lbl)
        x += 2.0 + text_w(lbl) + 9.0
    max_w = max(max_w, x)
    y += _LINE_HEIGHT + 3.0

    # -- section 3: base-pair covariation shading (the boxes) -------------
    header = "Base-pair covariation shading"
    txt(0.0, y, header)
    max_w = max(max_w, text_w(header))
    y += _LINE_HEIGHT
    for color, lbl in zip(_COV_COLORS, _COV_LABELS):
        x = 6.0
        y0 = y - 2.6 - _BOX_HEIGHT / 2
        els.append(
            f'<path fill="{color}" stroke="none" '
            f'd="M {_legend_num(x)} {_legend_num(y0)} '
            f'L {_legend_num(x)},{_legend_num(y0)}'
            f'L {_legend_num(x + _BOX_WIDTH)},{_legend_num(y0)}'
            f'L {_legend_num(x + _BOX_WIDTH)},{_legend_num(y0 + _BOX_HEIGHT)}'
            f'L {_legend_num(x)},{_legend_num(y0 + _BOX_HEIGHT)}Z"/>'
        )
        txt(x + _BOX_WIDTH + 2.0, y, lbl)
        max_w = max(max_w, x + _BOX_WIDTH + 2.0 + text_w(lbl))
        y += _LINE_HEIGHT

    return els, y + _LEGEND_MARGIN, max_w


def build_legend(params: R2RParams | None = None, tx: float = 0.0,
                 ty: float = 0.0) -> tuple[str, float, float]:
    """The legend as a complete ``<g id="graphclust2-legend">`` block placed
    at ``(tx, ty)``, plus its ``(height, width)`` in user units.

    Shared by :func:`add_legend` and the summary sheet (``stages/summary.py``)
    so the per-diagram legend and the sheet's single legend are identical
    apart from placement.
    """
    params = params or R2RParams()
    els, h, w = _build_legend_svg(params)
    block = (
        f'<g id="{_LEGEND_ID}" '
        f'transform="translate({_legend_num(tx)} {_legend_num(ty)})" '
        f'font-family="{_LEGEND_FONT}" '
        f'font-size="{_legend_num(_LEGEND_FONT_SIZE)}">\n'
        + "\n".join(els)
        + "\n</g>\n"
    )
    return block, h, w


def add_legend(svg_path: Path | str, params: R2RParams | None = None) -> Path:
    """Append a pipeline-generated colour legend to a rendered R2R SVG.

    Grows the SVG canvas downward (and sideways if the legend is wider than
    the diagram) and appends a ``<g id="graphclust2-legend">`` block
    explaining the diagram's three annotation channels — identity letters,
    presence circles and covariation boxes — with example symbols that
    replicate R2R's own primitives exactly (same font and font size as the
    structure's letters, same circle radius/stroke, same box dimensions and
    fills), so the legend matches the diagram and can still be fine-tuned in
    a vector editor.  The level thresholds come from ``params``, so a
    non-default ``--GSC-weighted-consensus`` run gets an accurate legend.

    The structure itself is left byte-identical; a diagram that already
    carries a legend is returned unchanged.  Non-SVG input raises
    :class:`ValueError`.
    """
    params = params or R2RParams()
    svg_path = Path(svg_path)
    if svg_path.suffix.lower() != ".svg":
        raise ValueError(
            f"add_legend: legend post-processing needs an SVG diagram, got "
            f"{svg_path.name!r}"
        )
    text = svg_path.read_text()
    if f'id="{_LEGEND_ID}"' in text:
        log.debug("legend already present in %s — leaving as is", svg_path.name)
        return svg_path

    root = re.search(r"<svg\b[^>]*>", text, re.DOTALL)
    if root is None:
        raise ValueError(f"add_legend: {svg_path.name} has no <svg> root")
    wm = re.search(r'\bwidth="([\d.]+)"', root.group(0))
    hm = re.search(r'\bheight="([\d.]+)"', root.group(0))
    if wm is None or hm is None:
        raise ValueError(
            f"add_legend: {svg_path.name}: <svg> root has no width/height"
        )
    width, height = float(wm.group(1)), float(hm.group(1))

    legend, legend_h, legend_w = build_legend(
        params, _LEGEND_MARGIN, height + _LEGEND_GAP)
    new_width = max(width, 2 * _LEGEND_MARGIN + legend_w)
    new_height = height + _LEGEND_GAP + legend_h

    new_root = root.group(0)
    new_root = re.sub(r'\bheight="[\d.]+"',
                      f'height="{_legend_num(new_height)}"', new_root)
    if new_width != width:
        new_root = re.sub(r'\bwidth="[\d.]+"',
                          f'width="{_legend_num(new_width)}"', new_root)
    text = text[:root.start()] + new_root + text[root.end():]

    end = text.rfind("</svg>")
    if end == -1:
        raise ValueError(f"add_legend: {svg_path.name} has no closing </svg>")
    text = text[:end] + legend + text[end:]

    svg_path.write_text(text)
    log.debug("appended colour legend to %s (canvas %.2f x %.2f -> "
              "%.2f x %.2f)", svg_path.name, width, height,
              new_width, new_height)
    return svg_path


# ---------------------------------------------------------------------------
# orchestration
# ---------------------------------------------------------------------------


def run_r2r_for_cluster(
    cm: Path | str,
    member_fasta: Path | str,
    outdir: Path | str,
    name: str,
    params: R2RParams | None = None,
    *,
    force: bool = False,
) -> R2RClusterResult:
    """cmalign -> r2r consensus -> r2r render for one final cluster.

    Writes ``<outdir>/<name>.aln.sto``, ``<name>.cons.sto`` and
    ``<name>.<svg|pdf>`` (plus ``.png`` when requested).  A ``<name>.r2r.done``
    marker short-circuits a completed cluster (``force=True`` to redo).  Any
    failure is captured in the returned result (``ok=False``) rather than
    raised, so one bad cluster cannot abort a batch.
    """
    params = params or R2RParams()
    cm, member_fasta = Path(cm), Path(member_fasta)
    outdir = ensure_dir(Path(outdir))

    ext = params.output_format.lower().lstrip(".")
    if ext not in ("svg", "pdf"):
        raise ValueError(
            f"R2RParams.output_format must be 'svg' or 'pdf', got "
            f"{params.output_format!r}"
        )

    aln = outdir / f"{name}.aln.sto"
    cons = outdir / f"{name}.cons.sto"
    diagram = outdir / f"{name}.{ext}"
    marker = outdir / f"{name}{_DONE_MARKER}"

    n_members = _count_fasta_records(member_fasta)

    if marker.exists() and not force:
        log.info("r2r already complete for cluster %s — skipping (use "
                 "force=True to redo)", name)
        return R2RClusterResult(
            name=name, outdir=outdir,
            alignment=aln if aln.exists() else None,
            consensus=cons if cons.exists() else None,
            diagram=diagram if diagram.exists() else None,
            png=diagram.with_suffix(".png") if diagram.with_suffix(".png").exists()
            else None,
            n_members=n_members, ok=True,
        )

    if n_members == 0:
        msg = f"no member sequences in {member_fasta}"
        log.warning("r2r cluster %s: %s", name, msg)
        return R2RClusterResult(
            name=name, outdir=outdir, alignment=None, consensus=None,
            diagram=None, png=None, n_members=0, ok=False, error=msg,
        )

    try:
        build_alignment(cm, member_fasta, aln, params)
        n_tiles = _untile_stockholm(aln)
        if n_tiles > 1:
            log.info("r2r: merged %d column-tile blocks of %s into one "
                     "alignment", n_tiles, aln.name)
        compute_consensus(aln, cons, params)
        try:
            render(cons, diagram, params)
        except RuntimeError as exc:
            if not (params.auto_break_pairs_retry
                    and any(m in str(exc) for m in _BROKEN_PAIRS_MARKERS)):
                raise
            log.info("r2r render for %s hit the broken-pair error — retrying "
                     "with '%s'", name, _AUTO_BREAK_PAIRS_GF)
            _enable_auto_break_pairs(cons)
            render(cons, diagram, params)
        if params.add_legend:
            if ext == "svg":
                add_legend(diagram, params)
            else:
                log.warning("add_legend=True but output_format=%r — the colour "
                            "legend only supports SVG output; skipping", ext)
        png = _make_png(diagram) if params.make_png else None
        marker.write_text(f"members={n_members}\n")
        return R2RClusterResult(
            name=name, outdir=outdir, alignment=aln, consensus=cons,
            diagram=diagram, png=png, n_members=n_members, ok=True,
        )
    except Exception as exc:  # a single bad cluster must not abort the batch
        log.warning("r2r failed for cluster %s: %s", name, exc, exc_info=True)
        return R2RClusterResult(
            name=name, outdir=outdir,
            alignment=aln if aln.exists() else None,
            consensus=cons if cons.exists() else None,
            diagram=diagram if diagram.exists() else None,
            png=None, n_members=n_members, ok=False, error=str(exc),
        )


def run_r2r_stage(
    clusters: Sequence[R2RClusterSpec],
    outdir: Path | str,
    params: R2RParams | None = None,
    *,
    force: bool = False,
    jobs: int = 1,
) -> R2RStageResult:
    """Diagram every cluster in ``clusters`` into ``outdir`` (e.g.
    ``results/r2r/``); returns the aggregate result.  Per-cluster failures are
    recorded, not raised.

    ``jobs > 1`` diagrams up to ``jobs`` clusters concurrently (each writes
    its own ``<name>.*`` files plus marker, and every work step is a
    subprocess call); the result order matches ``clusters``.
    """
    outdir = ensure_dir(Path(outdir))
    result = R2RStageResult(outdir=outdir)
    clusters = list(clusters)
    if jobs > 1 and len(clusters) > 1:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = [
                pool.submit(
                    run_r2r_for_cluster,
                    spec.cm, spec.member_fasta, outdir, spec.name, params,
                    force=force,
                )
                for spec in clusters
            ]
            result.results = [f.result() for f in futures]
    else:
        for spec in clusters:
            result.results.append(
                run_r2r_for_cluster(
                    spec.cm, spec.member_fasta, outdir, spec.name, params,
                    force=force,
                )
            )
    log.info("r2r stage: %d cluster(s) diagrammed, %d failed",
             result.n_ok, result.n_failed)
    return result