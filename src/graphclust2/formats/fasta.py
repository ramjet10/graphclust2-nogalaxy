"""FASTA I/O mirroring the semantics of the GraphClust Perl wrappers.

The original wrappers (``preprocessing.pl``, ``fasta2shrep_gspan.pl``, ...)
read FASTA files with a few idiosyncrasies that downstream stages depend on:

* header lines are matched with ``^>\\s?(\\S+)\\s*([\\S*\\s*]*)`` — the id is
  the first whitespace-delimited token, everything after it is the "header";
* optional "meta" lines ending in ``#TAG`` (e.g. ``... #SHAPE``) are kept
  separately per record instead of becoming part of the sequence;
* with ``make_unique`` every id gets a ``_<n>`` counter suffix so that
  duplicated input ids stay unique (the wrappers rely on this).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator, Sequence

_HEADER_RE = re.compile(r"^>\s?(\S+)\s*([\S*\s*]*)")
_META_RE = re.compile(r"(.+)\s+(#\S+)\s*$")


@dataclass
class FastaRecord:
    """One FASTA record: id, header text, sequence and meta annotations."""

    id: str
    header: str
    seq: str
    meta: dict[str, str] = field(default_factory=dict)

    @property
    def length(self) -> int:
        return len(self.seq)


def read_fasta_file(path: str | Path, make_unique: bool = True) -> list[FastaRecord]:
    """Read a FASTA file in the same way as the GraphClust Perl wrappers.

    Parameters
    ----------
    path:
        FASTA input file.
    make_unique:
        Append ``_<counter>`` (1-based, counting header lines) to every id so
        duplicated ids become unique.  This matches ``preprocessing.pl`` which
        calls ``read_fasta_file($file, 1)``.
    """
    records: list[FastaRecord] = []
    rec_id = ""
    header = ""
    meta: dict[str, str] = {}
    chunks: list[str] = []
    uniq_count = 0

    def flush() -> None:
        nonlocal rec_id, header, meta, chunks
        if rec_id:
            seq = "".join(chunks)
            records.append(FastaRecord(id=rec_id, header=header, seq=seq, meta=dict(meta)))
        rec_id = ""
        header = ""
        meta = {}
        chunks = []

    with open(path, "r") as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            m = _HEADER_RE.match(line)
            if m:
                flush()
                uniq_count += 1
                raw_id = m.group(1)
                rec_id = f"{raw_id}_{uniq_count}" if make_unique else raw_id
                header = m.group(2) or ""
                continue
            m = _META_RE.search(line)
            if m and rec_id:
                tag = m.group(2)
                meta[tag] = meta.get(tag, "") + m.group(1)
                continue
            if rec_id:
                chunks.append(line)
    flush()
    return records


def read_fasta_with_nonunique_headers(path: str | Path) -> list[FastaRecord]:
    """Read FASTA without making ids unique (used for prediction-tool outputs)."""
    return read_fasta_file(path, make_unique=False)


def write_fasta(path: str | Path, records: Sequence[FastaRecord], wrap: int = 0) -> None:
    """Write records as plain FASTA (optionally wrapped at ``wrap`` columns)."""
    with open(path, "w") as out:
        for rec in records:
            head = f">{rec.id} {rec.header}".rstrip() if rec.header else f">{rec.id}"
            out.write(head + "\n")
            seq = rec.seq
            if wrap > 0:
                for i in range(0, len(seq), wrap):
                    out.write(seq[i : i + wrap] + "\n")
            else:
                out.write(seq + "\n")


def iter_fasta(path: str | Path) -> Iterator[FastaRecord]:
    """Streaming FASTA reader (ids made unique like :func:`read_fasta_file`)."""
    for rec in read_fasta_file(path, make_unique=True):
        yield rec