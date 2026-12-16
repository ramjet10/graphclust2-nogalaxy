"""gSpan graph format I/O for GraphClust-2.

The gSpan encoding produced by ``structure_2_gspan.pl`` / ``fasta2shrep_gspan.pl``
and consumed by NSPDK is a line-based graph format::

    t # SEQID <id> <header> SEQLEN <len>       <- sequence ("top") header
    u # SEQID <id> ... ENERGY 0.00 SHAPE _ STRUCT <dots> SEQ <seq>   <- unstructured graph
    v <gi> <nt> <pos>                          <- nucleotide vertex (1-based pos)
    e <i> <j> > 1                              <- backbone edge
    s # SEQID <id> ... STRUCT <db> SEQ <seq>   <- structure graph header
    e <i> <j> s                                <- base-pair edge (trailing space!)
    v <gi> P                                   <- stack vertex
    e <gi> <x> p                               <- stack edge

Header prefixes:
  ``t``  sequence/top header (one per input sequence)
  ``u``  unstructured ("seq") graph  (added with -seq-graph-t)
  ``w``  window header               (RNAshapes flavor, per window)
  ``s``  structure graph             (one per shrep / provided structure)

Each header introduces a new connected component (graph); vertices and edges
following a header belong to that component until the next header.
"""

from __future__ import annotations

import bz2
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator


@dataclass
class GSpanHeader:
    """A parsed gSpan header line (``t``/``u``/``w``/``s`` ...)."""

    prefix: str  # "t", "u", "w", "s", ...
    raw: str  # the full header line (without trailing newline)
    seqid: str = ""
    fields: dict[str, str] = field(default_factory=dict)

    @classmethod
    def parse(cls, line: str) -> "GSpanHeader":
        # e.g. "t # SEQID SECIS_1  SEQLEN 63 "
        m = re.match(r"^(\S+)\s+#\s*(.*)$", line)
        prefix = m.group(1) if m else line.split(" ", 1)[0]
        body = m.group(2) if m else ""
        fields: dict[str, str] = {}
        # SEQID is the first token(s) up to the next known key
        seqid = ""
        tokens = body.split()
        i = 0
        if tokens and tokens[0] == "SEQID":
            i = 1
            if i < len(tokens):
                seqid = tokens[i]
                i += 1
        # remaining tokens are KEY value pairs
        while i < len(tokens):
            key = tokens[i]
            if key in ("SEQID",):
                i += 1
                continue
            # keys like SEQLEN, ENERGY, SHAPE, STRUCT, SEQ, WSIZE, ...
            if i + 1 < len(tokens) and not tokens[i + 1].startswith((">", "#")):
                # heuristic: a value follows unless next token looks like a new key
                fields[key] = tokens[i + 1]
                i += 2
            else:
                fields[key] = ""
                i += 1
        return cls(prefix=prefix, raw=line, seqid=seqid, fields=fields)


@dataclass
class GSpanVertex:
    gi: int
    label: str
    pos: int | None = None  # nucleotide position (1-based), None for P/abstract


@dataclass
class GSpanEdge:
    gi1: int
    gi2: int
    label: str  # "> 1", "s", "p", "n", "^r", "@r", ...


@dataclass
class GSpanGraph:
    """One connected component: a header plus its vertices and edges."""

    header: GSpanHeader
    vertices: list[GSpanVertex] = field(default_factory=list)
    edges: list[GSpanEdge] = field(default_factory=list)

    @property
    def n_vertices(self) -> int:
        return len(self.vertices)

    @property
    def n_edges(self) -> int:
        return len(self.edges)

    def vertex_gi(self) -> set[int]:
        return {v.gi for v in self.vertices}


_VER_RE = re.compile(r"^v\s+(\d+)\s+(\S+)(?:\s+(\d+))?\s*$")
_EDGE_RE = re.compile(r"^e\s+(\d+)\s+(\d+)\s+(.+?)\s*$")


def _open_maybe_bz2(path: str | Path, mode: str):
    path = Path(path)
    if path.suffix == ".bz2":
        return bz2.open(path, mode + "t")
    return open(path, mode)


def parse_gspan(path: str | Path) -> list[GSpanGraph]:
    """Parse a (optionally bz2-compressed) gSpan file into components."""
    graphs: list[GSpanGraph] = []
    current: GSpanGraph | None = None
    with _open_maybe_bz2(path, "r") as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if not line:
                continue
            if re.match(r"^[a-zA-Z]\s+#", line):
                current = GSpanGraph(header=GSpanHeader.parse(line))
                graphs.append(current)
                continue
            if current is None:
                # vertices/edges before any header — attach to an implicit graph
                current = GSpanGraph(header=GSpanHeader(prefix="?", raw=""))
                graphs.append(current)
            mv = _VER_RE.match(line)
            if mv:
                current.vertices.append(
                    GSpanVertex(
                        gi=int(mv.group(1)),
                        label=mv.group(2),
                        pos=int(mv.group(3)) if mv.group(3) else None,
                    )
                )
                continue
            me = _EDGE_RE.match(line)
            if me:
                current.edges.append(
                    GSpanEdge(gi1=int(me.group(1)), gi2=int(me.group(2)), label=me.group(3))
                )
                continue
    return graphs


def write_gspan(path: str | Path, lines: list[str] | Iterator[str], compress: bool = True) -> None:
    """Write raw gSpan lines to ``path`` (bz2-compressed by default)."""
    path = Path(path)
    if compress:
        with bz2.open(path, "wt") as fh:
            for line in lines:
                fh.write(line if line.endswith("\n") else line + "\n")
    else:
        with open(path, "w") as fh:
            for line in lines:
                fh.write(line if line.endswith("\n") else line + "\n")