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

import math
import re
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple, Sequence

from ..utils import ensure_dir, log, run_cmd
from .fonts import FONT_FAMILY

# ---------------------------------------------------------------------------
# Letter-overlap fixing (see ``_fix_overlaps`` below)
#
# R2R sometimes draws unpaired "bulge" nucleotides on a circular backbone that
# crosses nearby letters — the rendered diagram then shows overlapping letters
# (observed on MqsRNA cluster_3: the 5' bulge drawn as a ~286° circle crossing
# the 5' tail, 9 letter pairs closer than ``overlap_min_dist_pt``).  The fix
# chain:
#
#   render -> dumpInfoFile layout -> detect overlaps (< min distance) ->
#   attribute each overlap to a one-sided bulge -> try var_backbone_range
#   (straighten the backbone across the bulge) -> if still overlapping, try
#   place_explicit (pin the bulge's last letter above a nearby reference
#   letter) -> keep the best (fewest-overlap) render; never abort a cluster.
#
# Detection uses the layout section of r2r's ``dumpInfoFile`` output (inch
# coordinates; a ``#=GF R2R SetDrawingParam dumpInfoFile <path>`` line placed
# in the Stockholm input), never SVG parsing.
# ---------------------------------------------------------------------------

_BULGE_OPEN = set("([{<")
_BULGE_CLOSE = {")": "(", "]": "[", "}": "{", ">": "<"}
_PLACE_EXPLICIT_MAX_TRIES = 4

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

    # ---- letter-overlap fix chain (see module-level comment) ----
    # After the (possibly retried) render, check the rendered letter positions
    # for overlaps and try to repair them; failures never abort a cluster.
    fix_overlaps: bool = True
    # Two letters closer than this many points count as overlapping.
    overlap_min_dist_pt: float = 5.5
    # var_backbone_range is only injected for a one-sided bulge with at least
    # this many *alignment columns* (guards against degenerate 1-2 column
    # "bulges"); a gated-out bulge still gets the place_explicit fallback.
    vbr_min_bulge_cols: int = 10
    # If var_backbone_range does not clear the overlaps, fall back to a
    # place_explicit sweep (pin the bulge tip above a reference letter).
    place_explicit_fallback: bool = True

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
    # Which overlap fix (if any) won: "var_backbone_range" / "place_explicit";
    # None when no overlaps were found or no fix was attempted.
    overlap_fix: str | None = None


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
# letter-overlap detection and fix chain (R2RParams.fix_overlaps)
# ---------------------------------------------------------------------------

# r2r's ``dumpInfoFile`` layout rows carry at least pos/char/x/y; later r2r
# versions append more tab-separated flag fields, so extra fields are ignored.
_LAYOUT_ROW_MIN_FIELDS = 4


class _LayoutPoint(NamedTuple):
    """One drawn letter from a dumpInfoFile ``layout`` section."""
    pos: int    # drawing position (order r2r placed the letters)
    char: str   # the letter (matches the ``#=GC cons`` char at its column)
    x: float    # inches, right of the drawing's left edge
    y: float    # inches, above the drawing's bottom edge


class _Attempt(NamedTuple):
    """Outcome of one render-and-check pass of the fix chain."""
    overlaps: list[tuple[int, int, float]]  # (pos_i, pos_j, dist_pt)
    svg: Path                               # the rendered diagram
    pos_to_col: dict[int, int]             # layout pos -> alignment column


def _gc_row(lines: list[str], name: str) -> str | None:
    """Value of a ``#=GC <name>`` Stockholm row (trailing whitespace stripped),
    or ``None`` when the row is absent."""
    for line in lines:
        if line.startswith(f"#=GC {name}"):
            m = re.match(rf"^#=GC {name}\s+(\S.*)$", line)
            if m:
                return m.group(1).rstrip()
    return None


def _parse_layout(info_path: Path) -> tuple[dict[int, int], list[_LayoutPoint]]:
    """Parse r2r's ``dumpInfoFile`` output into ``(pos_to_col, points)``.

    The file carries ``posToAlignCol`` (N rows ``pos\\tcol``) and ``layout``
    (N rows ``pos\\tchar\\tx-in\\ty-in\\t…``) sections per drawing; the
    consensus input produces exactly one drawing, and the *first* one is
    returned.
    """
    pos_to_col: dict[int, int] = {}
    points: list[_LayoutPoint] = []
    mode: str | None = None      # "posToAlignCol" or "layout"
    remaining = 0
    with open(info_path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if not fields or not fields[0]:
                continue
            key = fields[0]
            if key == "drawingName" and (pos_to_col or points):
                break            # second drawing — keep the first only
            if key == "posToAlignCol":
                mode, remaining = "posToAlignCol", int(fields[1])
            elif key == "layout":
                mode, remaining = "layout", int(fields[1])
            elif mode == "posToAlignCol" and remaining > 0:
                pos_to_col[int(fields[0])] = int(fields[1])
                remaining -= 1
            elif mode == "layout" and remaining > 0:
                if len(fields) >= _LAYOUT_ROW_MIN_FIELDS:
                    points.append(_LayoutPoint(
                        int(fields[0]), fields[1],
                        float(fields[2]), float(fields[3]),
                    ))
                remaining -= 1
    return pos_to_col, points


def _find_overlaps(points: list[_LayoutPoint],
                   min_dist_pt: float) -> list[tuple[int, int, float]]:
    """Pairs of drawn letters closer than ``min_dist_pt`` points.

    Positions whose char is ``n`` (r2r's non-letter placeholder) are excluded —
    verified not to participate in real letter overlaps.  Layout coordinates are
    inches; 1 inch = 72 points.  Returns ``(pos_i, pos_j, dist_pt)`` sorted by
    ascending distance.
    """
    letters = [p for p in points if p.char != "n"]
    out: list[tuple[int, int, float]] = []
    for i in range(len(letters)):
        pi = letters[i]
        for j in range(i + 1, len(letters)):
            pj = letters[j]
            d_pt = math.hypot(pi.x - pj.x, pi.y - pj.y) * 72.0
            if d_pt < min_dist_pt:
                out.append((pi.pos, pj.pos, d_pt))
    out.sort(key=lambda t: t[2])
    return out


def _pair_list(ss_cons: str) -> list[tuple[int, int]]:
    """Stack-based bracket pairing of an SS_cons string (Infernal/R2R notation:
    only ``([{<`` / ``)]}>`` are paired columns; ``.``/``:`` unpaired, ``-``
    gap).  Returns sorted ``(i, j)`` with ``i < j``; unmatched closers are
    dropped."""
    stack: list[tuple[int, str]] = []
    pairs: list[tuple[int, int]] = []
    for i, c in enumerate(ss_cons):
        if c in _BULGE_OPEN:
            stack.append((i, c))
        elif c in _BULGE_CLOSE:
            for k in range(len(stack) - 1, -1, -1):
                if stack[k][1] == _BULGE_CLOSE[c]:
                    pairs.append((stack.pop(k)[0], i))
                    break
    pairs.sort()
    return pairs


def _one_sided_bulges(ss_cons: str) -> list[tuple[int, int]]:
    """One-sided internal loops (bulges) as ``(first_col, last_col)`` alignment
    ranges, deduplicated and sorted.

    Port of the validated ``scanbulge`` logic: for each pair, its inner pairs
    sorted by opener; two consecutive inner pairs ``(a1,b1)``/``(a2,b2)`` bound
    a bulge iff the 3' side (cols ``b2+1..b1-1``) holds no drawn columns while
    the 5' side (``a1+1..a2-1``) does.  Regions containing bracket columns are
    rejected — they are multiloops, not bulges (a spurious (73,111) region on
    MqsRNA cluster_3), and ``var_backbone_range`` requires an entirely
    single-stranded region anyway.
    """
    pairs = _pair_list(ss_cons)
    regions: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    for a, b in pairs:
        inner = sorted(q for q in pairs if a < q[0] and q[1] < b)
        for (a1, b1), (a2, b2) in zip(inner, inner[1:]):
            first, last = a1 + 1, a2 - 1
            if last < first or (first, last) in seen:
                continue
            if any(ss_cons[c] != "-" for c in range(b2 + 1, b1)):
                continue          # drawn cols on the 3' side too: symmetric loop
            if not any(ss_cons[c] != "-" for c in range(first, last + 1)):
                continue          # nothing drawn on the 5' side either
            if any(ss_cons[c] in _BULGE_OPEN or ss_cons[c] in _BULGE_CLOSE
                   for c in range(first, last + 1)):
                continue          # multiloop, not a bulge
            seen.add((first, last))
            regions.append((first, last))
    regions.sort()
    return regions


def _inject_r2r_drawing(lines: list[str], labels: dict[int, str],
                        commands: list[str]) -> list[str]:
    """Insert a ``#=GC R2R_LABEL`` row and ``#=GF R2R`` command rows into
    Stockholm ``lines`` (pure — returns new lines).

    The LABEL row goes *immediately after* the ``#=GC SS_cons`` row and the
    command rows *immediately after* the LABEL row.  The ordering is
    load-bearing: r2r silently ignores drawing commands whose labels it has not
    seen yet (verified on MqsRNA cluster_3, r2r 1.0.6).  Label chars are placed
    at 0-based alignment columns; all other columns get ``.``.
    """
    if any(l.startswith("#=GC R2R_LABEL") for l in lines):
        raise ValueError("Stockholm already carries a #=GC R2R_LABEL row")
    si = next((i for i, l in enumerate(lines)
               if l.startswith("#=GC SS_cons")), None)
    if si is None:
        raise ValueError("no #=GC SS_cons row — cannot place R2R labels")
    ss = _gc_row(lines, "SS_cons") or ""
    label = ["."] * len(ss)
    for col, ch in labels.items():
        if 0 <= col < len(ss):
            label[col] = ch
    out = list(lines)
    out.insert(si + 1, "#=GC R2R_LABEL        " + "".join(label))
    for k, cmd in enumerate(commands):
        out.insert(si + 2 + k, f"#=GF R2R {cmd}")
    return out


def _inject_var_backbone_lines(lines: list[str], first_col: int,
                               last_col: int) -> list[str]:
    """``lines`` + ``var_backbone_range`` straightening cols ``first_col``..
    ``last_col`` (labels Z/Y — the ordering verified on cluster_3)."""
    return _inject_r2r_drawing(
        lines, {first_col: "Z", last_col: "Y"}, ["var_backbone_range Z Y"],
    )


def _inject_place_explicit_lines(lines: list[str], ref_col: int,
                                 target_col: int, dist_units: float) -> list[str]:
    """``lines`` + ``place_explicit`` pinning the target letter ``dist_units``
    drawing units (1 unit = 0.105 in) along y relative to the reference letter
    (labels X/Y; negative = above the reference)."""
    return _inject_r2r_drawing(
        lines, {ref_col: "X", target_col: "Y"},
        [f"place_explicit Y X 0 0 0 0 {dist_units:g} 0"],
    )


def _inject_var_backbone(cons_sto: Path, first_col: int, last_col: int) -> None:
    """In-place :func:`_inject_var_backbone_lines` on a consensus Stockholm
    file."""
    lines = Path(cons_sto).read_text().splitlines()
    Path(cons_sto).write_text(
        "\n".join(_inject_var_backbone_lines(lines, first_col, last_col)) + "\n")


def _inject_place_explicit(cons_sto: Path, ref_col: int, target_col: int,
                           dist_units: float) -> None:
    """In-place :func:`_inject_place_explicit_lines` on a consensus Stockholm
    file."""
    lines = Path(cons_sto).read_text().splitlines()
    Path(cons_sto).write_text(
        "\n".join(_inject_place_explicit_lines(lines, ref_col, target_col,
                                               dist_units)) + "\n")


def _with_dump_row(lines: list[str], info_path: Path) -> list[str]:
    """Insert ``#=GF R2R SetDrawingParam dumpInfoFile <info_path>`` before the
    first sequence row (same insertion style as :func:`_enable_auto_break_pairs`;
    a plain render without this row produces no info file)."""
    out = list(lines)
    insert_at = next((i for i, l in enumerate(out)
                      if l and not l.startswith("#")), len(out))
    out.insert(insert_at, f"#=GF R2R SetDrawingParam dumpInfoFile {info_path}")
    return out


def _fix_letter_overlaps(cons_sto: Path, diagram: Path, name: str,
                         params: R2RParams) -> str | None:
    """Detect drawn-letter overlaps in ``diagram`` and try to repair them.

    Chain (see module comment): render-with-dump -> detect -> attribute the
    overlaps to a one-sided bulge -> ``var_backbone_range`` -> ``place_explicit``
    candidate sweep -> keep the best (fewest-overlap) render.  The winning
    variant is written back to ``cons_sto`` and its render copied over
    ``diagram``; on no-win the existing render is kept untouched.

    **Never raises** — every failure is logged and ``None`` returned, so a
    cluster whose overlaps cannot be fixed still keeps its (imperfect) diagram.
    Returns the winning fix name (``"var_backbone_range"`` /
    ``"place_explicit"``) or ``None``.
    """
    try:
        return _fix_letter_overlaps_inner(cons_sto, diagram, name, params)
    except Exception as exc:  # noqa: BLE001 — stage error contract
        log.warning("r2r overlap fix for %s failed (%s) — keeping the existing "
                    "render", name, exc)
        return None


def _fix_letter_overlaps_inner(cons_sto: Path, diagram: Path, name: str,
                               params: R2RParams) -> str | None:
    base_lines = cons_sto.read_text().splitlines()
    ss = _gc_row(base_lines, "SS_cons")
    cns = _gc_row(base_lines, "cons")
    if ss is None or cns is None:
        log.warning("r2r overlap check for %s: no SS_cons/cons row — skipping",
                    name)
        return None

    tmp = Path(tempfile.mkdtemp(prefix="graphclust2-r2r-fix-"))
    try:
        def attempt(tag: str, lines: list[str]) -> _Attempt | None:
            """Render ``lines`` with a layout dump and count overlaps.

            The temp input keeps the original basename: r2r embeds the input
            filename as the diagram title, so a renamed input would produce a
            different diagram.  ``None`` when the render or dump fails.
            """
            sto = tmp / cons_sto.name
            info = tmp / f"{tag}.info"
            sto.write_text("\n".join(_with_dump_row(lines, info)) + "\n")
            out = tmp / f"{tag}{diagram.suffix}"
            try:
                render(sto, out, params)
                pos_to_col, points = _parse_layout(info)
                return _Attempt(_find_overlaps(points,
                                               params.overlap_min_dist_pt),
                                out, pos_to_col)
            except Exception as exc:  # noqa: BLE001 — one failed attempt
                log.warning("r2r overlap-fix attempt %r for %s failed: %s",
                            tag, name, exc)
                return None

        base = attempt("base", base_lines)
        if base is None or not base.overlaps:
            return None    # clean (or undetectable) — keep the existing render
        n_base = len(base.overlaps)

        # --- attribute the overlaps to one-sided bulges -------------------
        def col_of(pos: int) -> int | None:
            return base.pos_to_col.get(pos)

        responsible: tuple[int, int] | None = None
        best_hits = 0
        for first, last in _one_sided_bulges(ss):
            hits = sum(
                1 for pi, pj, _ in base.overlaps
                if any(c is not None and first <= c <= last
                       for c in (col_of(pi), col_of(pj)))
            )
            if hits > best_hits:
                best_hits, responsible = hits, (first, last)
        if responsible is None:
            log.warning("r2r: %s has %d overlapping letter pair(s) but no "
                        "one-sided bulge contains them (closest: %s) — keeping "
                        "the existing render", name, n_base,
                        base.overlaps[:3])
            return None
        first, last = responsible

        # best-so-far: (n_overlaps, variant lines, svg, fix name); None lines
        # means "the original render".
        best: tuple[int, list[str] | None, Path | None, str | None] = \
            (n_base, None, None, None)

        def adopt(lines: list[str], svg: Path, fix: str) -> str:
            cons_sto.write_text("\n".join(lines) + "\n")
            shutil.copyfile(svg, diagram)
            return fix

        # --- Fix A: var_backbone_range (straighten the bulge backbone) ---
        # Gated on the bulge having enough alignment columns: a 1-2 column
        # "bulge" straightened this way is degenerate.  A gated-out bulge only
        # skips Fix A — the place_explicit fallback below still applies.
        if last - first + 1 >= params.vbr_min_bulge_cols:
            vbr_lines = _inject_var_backbone_lines(base_lines, first, last)
            res = attempt("vbr", vbr_lines)
            if res is not None:
                if not res.overlaps:
                    log.info("r2r: %s — %d overlapping letter pair(s) fixed "
                             "via var_backbone_range (bulge cols %d-%d)",
                             name, n_base, first, last)
                    return adopt(vbr_lines, res.svg, "var_backbone_range")
                if len(res.overlaps) < best[0]:
                    best = (len(res.overlaps), vbr_lines, res.svg,
                            "var_backbone_range")
        else:
            log.info("r2r: %s bulge cols %d-%d is smaller than "
                     "vbr_min_bulge_cols=%d — skipping var_backbone_range",
                     name, first, last, params.vbr_min_bulge_cols)

        # --- Fix B: place_explicit candidate sweep (keeps the letters) ----
        if params.place_explicit_fallback:
            drawn = [c for c in range(first, last + 1) if cns[c] != "-"]
            if not drawn:
                log.warning("r2r: %s bulge cols %d-%d has no drawn column — "
                            "place_explicit fallback skipped", name, first, last)
            else:
                target = drawn[-1]     # region is all-single-stranded, so the
                ref = next((c for c in range(first - 1, -1, -1)
                            if cns[c] != "-"), None)
                if ref is None:
                    log.warning("r2r: %s bulge cols %d-%d has no preceding "
                                "drawn column — place_explicit fallback skipped",
                                name, first, last)
                else:
                    candidates: list[float] = []
                    for d in (-(len(drawn) - 1), -(len(drawn) + 1),
                              len(drawn) - 1, len(drawn) + 1):
                        if d not in candidates:
                            candidates.append(d)
                    for d in candidates[:_PLACE_EXPLICIT_MAX_TRIES]:
                        pe_lines = _inject_place_explicit_lines(
                            base_lines, ref, target, d)
                        res = attempt(f"pe{d:+g}", pe_lines)
                        if res is None:
                            continue
                        if not res.overlaps:
                            log.info("r2r: %s — %d overlapping letter pair(s) "
                                     "fixed via place_explicit (ref col %d, "
                                     "target col %d, %g units)",
                                     name, n_base, ref, target, d)
                            return adopt(pe_lines, res.svg, "place_explicit")
                        if len(res.overlaps) < best[0]:
                            best = (len(res.overlaps), pe_lines, res.svg,
                                    "place_explicit")

        # --- no candidate fully cleared the overlaps ----------------------
        if best[1] is not None:
            n_best, best_lines, best_svg, best_fix = best
            assert best_lines is not None and best_svg is not None
            adopt(best_lines, best_svg, best_fix or "unknown")
            log.warning("r2r: %s — partial overlap fix via %s (%d -> %d "
                        "overlapping pairs remain); keeping the best render",
                        name, best_fix, n_base, n_best)
            return best_fix
        log.warning("r2r: %s — %d overlapping letter pair(s) could not be "
                    "fixed by any candidate; keeping the existing render",
                    name, n_base)
        return None
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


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
        overlap_fix = None
        if params.fix_overlaps:
            overlap_fix = _fix_letter_overlaps(cons, diagram, name, params)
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
            overlap_fix=overlap_fix,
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