"""Minimal Stockholm alignment format support.

Only the subset needed by GraphClust is implemented: parsing alignments into
{id: record}, column sub-slicing with gap-aware coordinate mapping (the
``splitStockholm.py`` helper) and writing back to Stockholm including the
``#=GF`` annotation lines.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

GAP_CHARS = set("-.~_")

_FEATURE_RE = re.compile(r"^(#\=[A-Z]{2}\s+\S+\s+.*)$")


@dataclass
class StockholmRecord:
    name: str
    seq: str
    features: dict[str, str] = field(default_factory=dict)


def parse_stockholm(path: str | Path) -> dict[str, StockholmRecord]:
    """Parse a Stockholm file into ``{first-sequence-id: record}`` style map.

    The returned dict keys are the alignment name (from the first sequence /
    ``#=GF ID``); each value holds every sequence of that alignment block.
    """
    blocks: dict[str, list[tuple[str, str]]] = {}
    feats: dict[str, dict[str, str]] = {}
    cur: str | None = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#") and not line.startswith("#=GC"):
                if line.startswith("#=GF"):
                    continue
                continue
            if line.startswith("#=GC"):
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                continue
            name, seq = parts[0], parts[1].replace(" ", "")
            blocks.setdefault(name, [])
            blocks[name].append((name, seq))
            cur = name
    # re-parse properly: alignment blocks are separated by blank lines
    result: dict[str, StockholmRecord] = {}
    blocks = _parse_blocks(path)
    for aln_name, seqs in blocks.items():
        rec = StockholmRecord(name=aln_name, seq=next(iter(seqs.values())) if seqs else "")
        for seq_name, seq in seqs.items():
            rec.features[seq_name] = seq
        result[aln_name] = rec
    return result


def _parse_blocks(path: str | Path) -> dict[str, dict[str, str]]:
    """Return ``{alignment_name: {seq_name: seq}}`` preserving order."""
    blocks: dict[str, dict[str, str]] = {}
    gf_id: str | None = None
    order: list[str] = []
    cur_seqs: dict[str, str] = {}
    cur_name: str | None = None

    def commit() -> None:
        nonlocal cur_seqs, cur_name, gf_id
        if cur_name and cur_seqs:
            blocks[cur_name] = dict(cur_seqs)
            if cur_name not in order:
                order.append(cur_name)
        cur_seqs = {}
        cur_name = None
        gf_id = None

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if not line.strip():
                commit()
                continue
            if line.startswith("#=GF"):
                m = re.match(r"#=GF\s+ID\s+(.*)$", line)
                if m:
                    gf_id = m.group(1).strip()
                continue
            if line.startswith("#"):
                continue  # other comments/annotations (#=GS, #=GC, plain #)
            if line.startswith("//"):
                commit()
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                continue
            name, seq = parts
            if cur_name is None:
                cur_name = gf_id or name
            if name not in cur_seqs:
                cur_seqs[name] = ""
            cur_seqs[name] += seq.replace(" ", "")
    commit()
    return blocks


def slice_alignment(
    record: StockholmRecord, start: int, end: int
) -> dict[str, str]:
    """Slice an alignment to ungapped coordinates ``start..end`` (0-based, end inclusive).

    Gap characters in the *first* sequence define the ungapped coordinate
    system, mirroring ``splitStockholm.py`` which maps ungapped fragment
    positions onto gapped alignment columns.
    """
    first = next(iter(record.features.values()))
    gap_before: list[int] = []
    gaps = 0
    for ch in first:
        gap_before.append(gaps)
        if ch in GAP_CHARS:
            gaps += 1
    col_start = start + gap_before[start]
    col_end = end + gap_before[end] + 1
    return {name: seq[col_start:col_end] for name, seq in record.features.items()}


def write_stockholm(path: str | Path, alignments: Sequence[tuple[str, dict[str, str]]]) -> None:
    """Write alignments as Stockholm: ``alignments`` is a list of ``(id, {seq: seq})``."""
    with open(path, "w") as out:
        for aln_id, seqs in alignments:
            out.write(f">{aln_id}\n")
            out.write(f"#=GF ID {aln_id}\n")
            for name, seq in seqs.items():
                out.write(f"{name} {seq}\n")
            out.write("\n")