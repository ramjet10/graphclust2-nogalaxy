"""gSpan encoding stage — port of ``structure_2_gspan.pl`` (and, for the
RNAshapes flavor, ``fasta2shrep_gspan.pl``).

This module implements the *RNAfold flavor* used by all three published
GraphClust-2 workflows: a fixed secondary structure is provided per sequence
(vrna-simple format) and encoded as a gSpan graph.  The RNAshapes flavor
(RNAshapes ensemble -> multiple shreps per window) is implemented in
:mod:`graphclust2.stages.gspan_rnashapes` and shares the low-level helpers
defined here.

Faithful port notes (see reference/GraphClust-1/galaxy_wrappers/GSPAN/
structure_2_gspan.pl):

* graph index (``gi``) is reset to 0 for **every** sequence;
* per sequence the output is a ``t`` header, then (with ``-seq-graph-t``) an
  unstructured ``u`` graph, then an ``s`` structure graph;
* ``u``/``s`` backbones emit *all vertices first, then all edges*;
* base-pair edges are ``e i j s`` **with a trailing space**, emitted in
  closing-bracket order;
* stack vertices (``v gi P``) are emitted after all pair edges, with four
  ``p`` edges each, for consecutive pairs in closing order that are nested by
  exactly one nucleotide on both sides.
"""

from __future__ import annotations

import bz2
import re
from dataclasses import dataclass
from pathlib import Path

from graphclust2.utils import ensure_dir, log, run_cmd

# ---------------------------------------------------------------------------
# vrna-simple / vrna-mea reader
# ---------------------------------------------------------------------------

_STRUCT_RE = re.compile(r"^([.\)\(]+)\s+(\S+)")


@dataclass
class VrnaRecord:
    """One record of a prediction-tool output (header + sequence + structures)."""

    header: str  # everything after '>'
    seq: str
    struct_mfe: str
    struct_mea: str

    @property
    def seq_id(self) -> str:
        m = re.match(r"(\S+)\s*([\S*\s*]*)", self.header)
        if not m:
            return self.header.strip()
        return m.group(1)

    @property
    def seq_header(self) -> str:
        m = re.match(r"(\S+)\s*([\S*\s*]*)", self.header)
        return m.group(2) if m else ""

    @property
    def length(self) -> int:
        return len(self.seq)


def read_vrna_fasta(path: str | Path, structure_type: str = "MFE") -> list[VrnaRecord]:
    """Parse a ViennaRNA prediction output (``vrna-simple`` / ``vrna-mea``).

    Mirrors ``read_vrna_fasta_with_nonunique_headers``: header lines start with
    ``>``, the first following non-structure line is the sequence, and lines
    matching ``^([.()]+)\\s+(\\S+)`` are structures (first one = MFE).  Spaces
    are stripped from the sequence.
    """
    records: list[VrnaRecord] = []
    header: str | None = None
    seq_chunks: list[str] = []
    seq_read = 0
    struct_mfe = ""
    struct_mea = ""
    mfe_read = 0
    format_mea = structure_type.upper() == "MEA"

    def flush() -> None:
        nonlocal header, seq_chunks, seq_read, struct_mfe, struct_mea, mfe_read
        if header is not None:
            seq = "".join(seq_chunks)
            seq = re.sub(r"\s*", "", seq)  # do not allow spaces in sequence
            records.append(
                VrnaRecord(
                    header=header,
                    seq=seq,
                    struct_mfe=struct_mfe,
                    struct_mea=struct_mea,
                )
            )
        header = None
        seq_chunks = []
        seq_read = 0
        struct_mfe = ""
        struct_mea = ""
        mfe_read = 0

    with open(path, "r") as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                flush()
                header = line[1:]
                continue
            if header is not None:
                ms = _STRUCT_RE.match(line)
                if ms:
                    cur_struct = ms.group(1)
                    if mfe_read == 0:
                        struct_mfe += cur_struct
                        mfe_read = 1
                    elif format_mea and "MEA" in line:
                        struct_mea += cur_struct
                elif seq_read == 0:
                    seq_chunks.append(line)
                    seq_read = 1
    flush()

    if structure_type.upper() == "MEA":
        # caller picks struct_mea via the returned records
        pass
    return records


# ---------------------------------------------------------------------------
# low-level graph emission helpers (port of the *_graph / get*Header subs)
# ---------------------------------------------------------------------------


def get_backbone_graph(
    win_seq: str,
    curr_gi: int,
    win_start: int,
    crop_left: int,
    crop_right: int,
) -> list[str]:
    """Nucleotide vertices + backbone edges (vertices first, then edges).

    Port of ``getBackboneGraph`` (without the ``-vp`` capitalization option).
    ``win_seq`` and positions are converted T->U as in the original.
    """
    win_seq = win_seq.translate(str.maketrans("tT", "uU"))
    seq = list(win_seq)
    vert: list[str] = []
    edg: list[str] = []

    curr_abs_pos = win_start + crop_left
    gi = curr_gi + crop_left

    vert.append(f"v {gi} {seq[crop_left]} {curr_abs_pos}")
    for idx in range(crop_left + 1, crop_right + 1):
        curr_abs_pos += 1
        gi += 1
        vert.append(f"v {gi} {seq[idx]} {curr_abs_pos}")
        edg.append(f"e {gi - 1} {gi} > 1")

    return vert + edg


def get_struct_graph(
    struct: str,
    curr_gi: int,
    win_size: int,
    stacks: bool,
) -> tuple[list[str], int]:
    """Base-pair edges (+ optional stack vertices/edges).

    Port of ``getStructGraph``.  Pair edges use ``gi = curr_gi + position``
    and are emitted in closing-bracket order with a trailing space.  Stack
    vertices are emitted afterwards using gi values starting at
    ``curr_gi + win_size``.
    """
    chars = list(struct)
    edg: list[str] = []
    starts: list[int] = []
    pairs: list[tuple[int, int]] = []

    for idx in range(len(chars)):
        if chars[idx] == "(":
            starts.append(idx)
        elif chars[idx] == ")":
            start = curr_gi + starts.pop()
            end = curr_gi + idx
            edg.append(f"e {start} {end} s ")
            pairs.append((start, end))

    gi = curr_gi + win_size
    stacking: list[str] = []
    if stacks:
        for i in range(1, len(pairs)):
            curr_start, curr_end = pairs[i]
            prev_start, prev_end = pairs[i - 1]
            if curr_start == prev_start - 1 and curr_end == prev_end + 1:
                stacking.append(f"v {gi} P")
                stacking.append(f"e {gi} {prev_start} p")
                stacking.append(f"e {gi} {prev_end} p")
                stacking.append(f"e {curr_start} {gi} p")
                stacking.append(f"e {curr_end} {gi} p")
                gi += 1

    return edg + stacking, gi


# ---------------------------------------------------------------------------
# header helpers
# ---------------------------------------------------------------------------


def get_graph_header_structure_given(seq_id: str, seq_header: str, seq_len: int) -> str:
    """``t #`` sequence header (port of ``getGraphHeaderStructureGiven``)."""
    ret = f"t # SEQID {seq_id} "
    if seq_header is not None:
        ret += f"{seq_header} "
    ret += f"SEQLEN {seq_len} "
    return ret + "\n"


def _strip_header_prefix(win_head: str) -> str:
    # port of perl ``$winHead =~ s/w # //; $winHead =~ s/t # //;``
    # (first occurrence, not anchored)
    win_head = win_head.rstrip("\n").rstrip("\r")
    win_head = re.sub(r"w # ", "", win_head, count=1)
    win_head = re.sub(r"t # ", "", win_head, count=1)
    return win_head


def get_shape_header(win_head: str, shrep: list[str]) -> str:
    """``s #`` header for one structure/shrep component (port of getShapeHeader)."""
    body = _strip_header_prefix(win_head)
    ret = f"s # {body} "
    ret += " ".join(shrep[1:])
    return ret + "\n"


def get_seq_header(win_head: str, shrep: list[str]) -> str:
    """``u #`` header for the unstructured sequence component."""
    body = _strip_header_prefix(win_head)
    ret = f"u # {body} "
    ret += " ".join(shrep[1:])
    return ret + "\n"


# ---------------------------------------------------------------------------
# per-window / per-sequence conversion
# ---------------------------------------------------------------------------


def convert_seq_window(
    win_seq: str,
    win_size_real: int,
    win_start: int,
    curr_gi: int,
    win_head: str,
) -> tuple[list[str], int]:
    """Emit the unstructured (``u``) graph for a window (port of convertSeqWindow).

    Returns (lines, new_gi).  The sequence alphabet is upper-cased (no
    ``-change-seq-graph-alph``), matching the default used by GraphClust-2.
    """
    seq_graph_sequence = win_seq.upper()
    dots = "." * win_size_real
    seq_shrep = [dots, "ENERGY", "0.00", "SHAPE", "_", "STRUCT", dots, "SEQ", seq_graph_sequence]
    backbone = get_backbone_graph(seq_graph_sequence, curr_gi, win_start, 0, win_size_real - 1)
    lines = [get_seq_header(win_head, seq_shrep).rstrip("\n")] + backbone
    return lines, curr_gi + win_size_real


def convert_structure(
    structs: list[str],
    win_seq: str,
    win_size_real: int,
    win_start: int,
    curr_gi: int,
    win_head: str,
    stacks: bool,
) -> tuple[list[str], int]:
    """Emit structure (``s``) graphs for one or more dot-bracket structures.

    Port of ``convertStructure`` (non-``-abstr`` path, ``cue`` disabled).
    ``structs`` is the list of dot-bracket strings to encode (usually one for
    the RNAfold flavor, many for the RNAshapes flavor).
    """
    lines: list[str] = []
    for struct in structs:
        crop_left = 0
        crop_right = len(struct) - 1

        backbone = get_backbone_graph(win_seq, curr_gi, win_start, crop_left, crop_right)

        # structure graph (basic edges + stacks), gi starts at curr_gi
        struct_lines, curr_gi = get_struct_graph(struct, curr_gi, win_size_real, stacks)

        # shrep header info: STRUCT <db> SEQ <seq> appended to the shrep record
        crop_length = crop_right - crop_left + 1
        shrep_struct = struct[crop_left : crop_left + crop_length]
        shrep_seq = win_seq[crop_left : crop_left + crop_length]
        shrep = [struct, "ENERGY", "0.00", "SHAPE", "#SHAPE", "STRUCT", shrep_struct, "SEQ", shrep_seq]

        lines.append(get_shape_header(win_head, shrep).rstrip("\n"))
        lines.extend(backbone)
        if struct_lines:
            lines.extend(struct_lines)

    return lines, curr_gi


# ---------------------------------------------------------------------------
# stage entry point (RNAfold flavor)
# ---------------------------------------------------------------------------


@dataclass
class GSpanParams:
    """Parameters for the structure->gSpan stage."""

    input_format: str = "vrna-simple"
    structure_type: str = "MFE"
    stacks: bool = True
    seq_graph_t: bool = True
    abstr: bool = False
    group_size: int = 10000
    no_structure: bool = False


def run_gspan_fold(
    input_file: str | Path,
    out_dir: str | Path,
    params: GSpanParams | None = None,
    prefix: str | None = None,
    force: bool = False,
) -> list[Path]:
    """Encode fixed structures into grouped gSpan files (RNAfold flavor).

    Port of the ``structure_2_gspan.pl`` execution block.  Writes one
    bz2-compressed ``{group_idx}.group.gspan.bz2`` per ``group_size``
    sequences into ``out_dir`` and returns their paths.

    Resume: when all ``ceil(n/group_size)`` expected group files already
    exist and are non-empty, the stage short-circuits and returns them
    (pass ``force=True`` to redo).
    """
    params = params or GSpanParams()
    out_dir = ensure_dir(out_dir)

    records = read_vrna_fasta(input_file, params.structure_type)
    if params.structure_type.upper() == "MEA":
        for rec in records:
            rec.struct_mfe = rec.struct_mea

    n_groups = (len(records) + params.group_size - 1) // params.group_size
    stem = f"{prefix}." if prefix else ""
    expected = [
        out_dir / f"{stem}{i}.group.gspan" for i in range(1, n_groups + 1)
    ]
    if not force and all(
        p.exists() and p.stat().st_size > 0 for p in expected
    ):
        log.info("gSpan: %d group file(s) already present in %s — skipping "
                 "(use force to redo)", n_groups, out_dir)
        return expected

    log.info("gSpan: encoding %d sequences from %s", len(records), input_file)

    written: list[Path] = []
    group_idx = 0
    current_lines: list[str] = []
    current_path: Path | None = None

    def close_group() -> None:
        nonlocal current_path
        if current_path is not None:
            _write_bz2(current_path, current_lines)
            written.append(current_path)
            current_path = None
            current_lines.clear()

    for seq_no, rec in enumerate(records, start=1):
        # group file rotation (port of the $i_groupsize logic)
        if (seq_no - 1) % params.group_size == 0:
            close_group()
            group_idx = (seq_no - 1) // params.group_size + 1
            stem = f"{group_idx}.group.gspan"
            if prefix:
                stem = f"{prefix}.{stem}"
            current_path = out_dir / stem

        seq_id = rec.seq_id
        seq_header = rec.seq_header
        seq_len = rec.length
        graph_header = get_graph_header_structure_given(seq_id, seq_header, seq_len)
        current_lines.append(graph_header.rstrip("\n"))

        gi = 0
        if params.seq_graph_t:
            u_lines, gi = convert_seq_window(rec.seq, seq_len, 1, gi, graph_header)
            current_lines.extend(u_lines)

        if not params.no_structure and rec.struct_mfe:
            s_lines, gi = convert_structure(
                [rec.struct_mfe], rec.seq, seq_len, 1, gi, graph_header, params.stacks
            )
            current_lines.extend(s_lines)

    close_group()
    log.info("gSpan: wrote %d group file(s) to %s", len(written), out_dir)
    return written


def _write_bz2(path: Path, lines: list[str]) -> None:
    with bz2.open(path, "wt") as fh:
        for line in lines:
            fh.write(line + "\n")