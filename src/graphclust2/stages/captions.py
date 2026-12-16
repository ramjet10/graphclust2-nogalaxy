"""Per-cluster stats captions next to the R2R diagram title.

The pipeline's post-render annotation step (after the R2R diagrams, before
the summary sheet): next to each diagram's ``cluster_N.cons`` title, a small
caption reports what the cluster is and how confident the displayed model is:

* **members / models** — from ``cluster.final.stats`` (SEQS / MODELS);
* **median cmsearch bitscore + worst evalue** — the model-to-member evidence
  (the ``#=GS ... SCORE/EVALUE`` lines of the consensus Stockholm);
* **mean member MFE per nt** — joined from the preprocessing fold output
  (``GSPAN/data.fasta.fold``) by fragment key (Stockholm sanitises ``#`` to
  ``_``, so ``SEQ299_1_87_+`` -> ``SEQ299#1#87#+``);
* **% conserved / % covariation columns** — from the ``#=GC conss`` /
  ``#=GC cov_SS_cons`` annotations of the consensus alignment.

Everything is parsed from files already on disk — no new tool runs.  The
caption sits in its own ``<g id="graphclust2-caption">`` group directly
below the title; everything the r2r tool drew (structure, and the colour
legend when present) is wrapped in a ``<g id="graphclust2-shift">``
translate group so it starts below the caption block, and the canvas grows
downward.  The structure's own markup stays byte-identical, and the summary
sheet inherits caption + shifted body through the embedded document.
Idempotent: re-running with the same numbers is a no-op.
"""

from __future__ import annotations

import re
import statistics
from pathlib import Path

from ..utils import log
from .fonts import FONT_FAMILY, retarget_fonts

__all__ = [
    "parse_final_stats",
    "cons_evidence",
    "load_fold_energies",
    "member_key",
    "mean_mfe_per_nt",
    "caption_lines",
    "add_caption",
    "run_caption_stage",
]

_CAPTION_ID = "graphclust2-caption"
_SHIFT_ID = "graphclust2-shift"

_FONT_SIZE = 7.0
_LINE_HEIGHT = 8.0
_CAP_TOP = 9.0      # title baseline -> first caption baseline
_CAP_PAD = 3.0      # caption block bottom -> shifted structure top
_EDGE = 4.0         # keep this much canvas to the right of the caption
_CHAR_WIDTH = 0.52  # em-width estimate (same estimator as the legend)

_FINAL_STATS_RE = re.compile(
    r"CLUSTER\s+(\d+)\s+SEQS\s+(\d+)\s+IDS_UNIQUE\s+(\d+)\s+MODELS\s+(\d+)")
_EVIDENCE_RE = re.compile(r"SCORE\s+([\d.]+)\s+EVALUE\s+([\d.eE+-]+)")
_GC_RE = re.compile(r"#=GC\s+(cons|conss|cov_SS_cons)\s+(\S+)")
# the whole title block: <text ...><tspan ... font-size="12">NAME</tspan></text>
_TITLE_RE = re.compile(
    r'<text\b[^>]*>\s*<tspan\b[^>]*font-size="12"[^>]*>[^<]*</tspan>\s*</text>',
    re.DOTALL)
_XY_RE = re.compile(r'\b([xy])="([-\d.]+)"')
_KEY_RE = re.compile(r"^SEQ(\d+)_(\d+)_(\d+)_([+-])$")


def _num(x: float) -> str:
    s = f"{x:.4f}".rstrip("0").rstrip(".")
    return s if s else "0"


def _esc(s: str) -> str:
    """Escape + entity-encode so the SVG stays pure ASCII (like the legend)."""
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return "".join(c if ord(c) < 128 else f"&#{ord(c)};" for c in s)


# --------------------------------------------------------------------- inputs


def parse_final_stats(path: Path | str) -> dict[int, tuple[int, int]]:
    """``{cluster idx: (n_members, n_models)}`` from ``cluster.final.stats``."""
    out: dict[int, tuple[int, int]] = {}
    for m in _FINAL_STATS_RE.finditer(Path(path).read_text()):
        idx, seqs, _uniq, models = (int(g) for g in m.groups())
        out[idx] = (seqs, models)
    return out


def cons_evidence(cons: Path | str) -> dict | None:
    """Confidence measures parsed from the consensus Stockholm, or ``None``
    when the file has no consensus annotations.

    Keys: ``med_bits`` (median cmsearch bitscore), ``worst_evalue``,
    ``pct_conserved`` (columns at a weighted-conservation level 1-3, i.e.
    >= 75% identity), ``pct_cov`` (covariation among paired columns).
    """
    text = Path(cons).read_text()
    scores = [float(m[0]) for m in _EVIDENCE_RE.findall(text)]
    evalues = [float(m[1]) for m in _EVIDENCE_RE.findall(text)]
    gc = {name: val for name, val in _GC_RE.findall(text)}
    if not scores and "conss" not in gc:
        return None
    out: dict = {}
    if scores:
        out["med_bits"] = statistics.median(scores)
        out["worst_evalue"] = max(evalues)
    conss = gc.get("conss", "")
    if conss:
        out["pct_conserved"] = 100.0 * sum(c in "123" for c in conss) / len(conss)
    cov = gc.get("cov_SS_cons", "")
    paired = sum(c in "012" for c in cov)
    if paired:
        out["pct_cov"] = 100.0 * cov.count("2") / paired
    return out


def load_fold_energies(fold: Path | str) -> dict[str, tuple[float, int]]:
    """``{fragment key: (mfe kcal/mol, length)}`` from a ViennaRNA
    'simple' fold file (``>idx KEY ...`` / sequence / ``(((...))) (-32.40)``)."""
    out: dict[str, tuple[float, int]] = {}
    lines = Path(fold).read_text().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith(">"):
            toks = lines[i].lstrip(">").split()
            key = toks[1] if len(toks) > 1 else None
            seq = lines[i + 1].strip() if i + 1 < len(lines) else ""
            m = re.search(r"\(([-\d.]+)\)\s*$", lines[i + 2] if i + 2 < len(lines) else "")
            if key and seq and m:
                out[key] = (float(m.group(1)), len(seq))
            i += 3
        else:
            i += 1
    return out


def member_key(name: str) -> str:
    """Undo Stockholm's name sanitising: ``SEQ299_1_87_+`` -> ``SEQ299#1#87#+``
    (the key the fold file uses).  Names that don't match are returned as-is."""
    m = _KEY_RE.match(name)
    return f"SEQ{m.group(1)}#{m.group(2)}#{m.group(3)}#{m.group(4)}" if m else name


def mean_mfe_per_nt(member_names, energies) -> float | None:
    """Mean MFE per nt over the members present in ``energies``."""
    vals = [energies[member_key(n)][0] / energies[member_key(n)][1]
            for n in member_names if member_key(n) in energies]
    if not vals:
        return None
    return statistics.fmean(vals)


def read_member_names(fasta: Path | str) -> list[str]:
    """First token of every ``>`` header (the fragment key)."""
    names = []
    for line in Path(fasta).read_text().splitlines():
        if line.startswith(">"):
            names.append(line[1:].split()[0])
    return names


# ------------------------------------------------------------------ caption


def caption_lines(members: int | None, models: int | None,
                  evidence: dict | None, mfe: float | None) -> list[str]:
    """The caption's text lines (``·`` separators; ``add_caption`` encodes)."""
    head = []
    if members is not None:
        head.append(f"{members} members")
    if models is not None:
        head.append(f"{models} models")
    lines = [" · ".join(head)] if head else []
    mid = []
    if evidence and "med_bits" in evidence:
        mid.append(f"median bitscore {evidence['med_bits']:.0f}")
        mid.append(f"worst evalue {evidence['worst_evalue']:.0e}")
    if mid:
        lines.append(" · ".join(mid))
    foot = []
    if mfe is not None:
        foot.append(f"MFE {mfe:.2f}/nt")
    if evidence and "pct_conserved" in evidence:
        foot.append(f"{evidence['pct_conserved']:.0f}% conserved")
    if evidence and "pct_cov" in evidence:
        foot.append(f"{evidence['pct_cov']:.0f}% covariation")
    if foot:
        lines.append(" · ".join(foot))
    return lines


def _caption_group(lines: list[str], tx: float, ty: float) -> str:
    texts = "\n".join(
        f'<text x="{_num(tx)}" y="{_num(ty + i * _LINE_HEIGHT)}" '
        f'fill="#000000">{_esc(ln)}</text>'
        for i, ln in enumerate(lines)
    )
    return (f'<g id="{_CAPTION_ID}" font-family="{FONT_FAMILY}" '
            f'font-size="{_num(_FONT_SIZE)}">\n{texts}\n</g>\n')


def add_caption(svg_path: Path | str, lines: list[str]) -> Path:
    """Insert a stats caption block directly below the diagram's title.

    The caption lives in its own ``<g id="graphclust2-caption">`` group;
    everything r2r drew (the structure, plus the colour legend when present)
    is wrapped in a ``<g id="graphclust2-shift">`` translate group so it
    starts below the caption, and the canvas grows downward (sideways too if
    the caption is wider than the canvas).  The structure markup itself stays
    byte-identical.  Re-running with identical lines is a no-op; different
    lines replace the old caption in place.
    """
    svg_path = Path(svg_path)
    text = svg_path.read_text()
    if not lines:
        return svg_path

    # idempotent: same caption already there -> no-op
    if _existing_lines(text) == [_esc(ln) for ln in lines]:
        return svg_path

    # normalise: strip any previous caption and unwrap its shift group, so we
    # always work from title + raw r2r content (structure [+ legend])
    text = re.sub(
        rf'<g id="{_CAPTION_ID}".*?</g>\n?', "", text, flags=re.DOTALL)
    text = _unwrap_shift(text)

    root_m = re.search(r"<svg\b[^>]*>", text, re.DOTALL)
    if root_m is None:
        raise ValueError(f"add_caption: {svg_path.name} has no <svg> root")
    root = root_m.group(0)
    width = float(re.search(r'width="([\d.]+)"', root).group(1))
    height = float(re.search(r'height="([\d.]+)"', root).group(1))

    # title anchor: the unique <text> block holding the font-size=12 tspan
    tm = _TITLE_RE.search(text)
    if tm is None:
        raise ValueError(
            f"add_caption: {svg_path.name} has no font-size=12 title")
    tx, ty = 0.0, 8.0
    for axis, val in _XY_RE.findall(tm.group(0)):
        if axis == "x":
            tx = float(val)
        else:
            ty = float(val)

    cap_h = len(lines) * _LINE_HEIGHT + _CAP_PAD
    cap_w = max(len(ln) for ln in lines) * _CHAR_WIDTH * _FONT_SIZE
    new_width = max(width, tx + cap_w + _EDGE)
    new_height = height + cap_h

    # caption block right below the title, then everything r2r drew shifted
    # down so it starts under the caption
    group = _caption_group(lines, tx, ty + _CAP_TOP)
    end = text.rindex("</svg>")
    wrapped = (f'<g id="{_SHIFT_ID}" '
               f'transform="translate(0 {_num(cap_h)})">\n'
               f"{text[tm.end():end]}</g>\n")
    text = text[:tm.end()] + "\n" + group + wrapped + text[end:]

    new_root = root
    if new_width > width:
        new_root = re.sub(r'\bwidth="[-\d.]+"',
                          f'width="{_num(new_width)}"', new_root)
    new_root = re.sub(r'\bheight="[-\d.]+"',
                      f'height="{_num(new_height)}"', new_root)
    text = text[:root_m.start()] + new_root + text[root_m.end():]
    svg_path.write_text(text)
    log.debug("added stats caption to %s (%d line(s), canvas %.2f x %.2f -> "
              "%.2f x %.2f)", svg_path.name, len(lines), width, height,
              new_width, new_height)
    return svg_path


def _unwrap_shift(text: str) -> str:
    """Remove the shift wrapper, keeping its inner content (inverse of the
    wrap ``add_caption`` applies).  The wrapper is the outermost appended
    group, so its closing tag is the last ``</g>`` before ``</svg>``."""
    m = re.search(rf'<g id="{_SHIFT_ID}"[^>]*>\n?', text)
    if m is None:
        return text
    text = text[:m.start()] + text[m.end():]
    end = text.rindex("</svg>")
    close = text.rfind("</g>", 0, end)
    if close != -1:
        stop = close + len("</g>")
        while stop < end and text[stop] in "\r\n":
            stop += 1
        text = text[:close] + text[stop:]
    return text


def _existing_lines(text: str) -> list[str] | None:
    m = re.search(rf'<g id="{_CAPTION_ID}".*?</g>', text, re.DOTALL)
    if m is None:
        return None
    return [t for t in re.findall(r"<text[^>]*>([^<]*)</text>", m.group(0))]


# ------------------------------------------------------------- stage driver


def run_caption_stage(
    cluster_results,
    final_stats: Path | str,
    fold: Path | str | None,
    results_dir: Path | str | None = None,
) -> int:
    """Annotate every rendered diagram in ``cluster_results`` (R2R cluster
    results) with its stats caption; returns the number of diagrams captioned.

    ``final_stats`` is ``cluster.final.stats``; ``fold`` the preprocessing
    fold file (optional — without it the MFE measure is skipped);
    ``results_dir`` the collection RESULTS dir holding ``<idx>.cluster.all.fa``
    (optional — without it the MFE measure is skipped).
    """
    stats = parse_final_stats(final_stats)
    energies = load_fold_energies(fold) if fold and Path(fold).exists() else {}
    n = 0
    for res in cluster_results:
        if not res.ok or res.diagram is None:
            continue
        # portability: r2r hardcodes Bitstream Vera Sans into the glyph
        # markup; retarget to the portable family once (idempotent), so the
        # diagrams — and the sheet inheriting their bodies — name a font
        # Linux systems and vector editors actually ship.
        text, swapped = retarget_fonts(res.diagram.read_text())
        if swapped:
            res.diagram.write_text(text)
        idx = int(re.search(r"(\d+)", res.name).group(1))
        members, models = stats.get(idx, (None, None))
        evidence = cons_evidence(res.consensus) if res.consensus else None
        mfe = None
        if results_dir and energies:
            members_fa = Path(results_dir) / f"{idx}.cluster.all.fa"
            if members_fa.exists():
                mfe = mean_mfe_per_nt(read_member_names(members_fa), energies)
        lines = caption_lines(members, models, evidence, mfe)
        if lines:
            add_caption(res.diagram, lines)
            n += 1
    log.info("stats captions: %d diagram(s) annotated", n)
    return n