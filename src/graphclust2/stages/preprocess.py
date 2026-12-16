"""Preprocessing stage — Python port of ``preprocessing.pl``.

Splits input FASTA sequences into windowed fragments, masks long N stretches,
and writes the fragment table consumed by every downstream stage:

``data.fasta``            fragment sequences (id, key, ORIGID, ORIGHEAD)
``data.names``            one line per fragment: id, key, ORIGID, ORIGHEAD
``data.map``              id + fragment key
``data.lens``             fragment lengths (one per line)
``data.fasta.all_frags``  all fragments before window filtering
``orig.fasta``            original input sequences
``data.fasta.scan``       original sequences keyed SEQ<idx> (cmsearch input)
``data.locations``        genomic locations per original sequence
``fragments.splitMasked.list``  mask/length decision list (column formatted)

Fragment keys have the form ``SEQ<seq_idx>#<abs_start>#<abs_end>#<strand>``
with 1-based inclusive coordinates on the plus strand.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from ..formats.fasta import FastaRecord, read_fasta_file
from ..utils import ensure_dir, log

SEQPREFIX = "SEQ"


@dataclass
class PreprocessParams:
    """Parameters mirroring the Preprocessing Galaxy tool (preproc.xml)."""

    max_length: int = 10000  # window size
    win_shift: int = 100  # window shift in percent
    min_seq_length: int = 5
    max_n_stretch: int = 15


@dataclass
class Fragment:
    """One processed fragment."""

    frag_id: str  # sequential output id ("1", "2", ...)
    key: str  # SEQ<idx>#<start>#<end>#+
    seq_idx: int  # 1-based index of the source sequence
    seq_id: str  # source sequence id (unique-ified)
    header: str  # source header text
    start: int  # 1-based absolute start on source sequence
    end: int  # 1-based absolute end on source sequence
    seq: str

    @property
    def length(self) -> int:
        return len(self.seq)


@dataclass
class PreprocessResult:
    fragments: list[Fragment]
    records: list[FastaRecord]
    outdir: Path
    stats: dict[str, object] = field(default_factory=dict)


# --------------------------------------------------------------------------
# port of splitMasked()
# --------------------------------------------------------------------------


def split_masked(seq: str, max_n: int) -> list[str]:
    """Split a sequence at N stretches longer than ``max_n``.

    N runs of length <= max_n are appended to the preceding fragment (or to
    the first fragment if none exists yet).  N runs longer than max_n become
    standalone fragments (which :func:`split_length_shift` will drop).
    """
    seq_frags: list[str] = []
    pos = 0
    n = len(seq)
    # NOTE: curr_n_frag/curr_frag persist across outer iterations — the perl
    # code declares them outside the while loop and carries a trailing "N"
    # over to the next fragment via `$curr_N_frag = $curr_nt if $curr_nt eq "N"`.
    curr_n_frag = ""
    curr_frag = ""
    while pos < n:
        curr_nt = seq[pos]
        pos += 1

        # N-run: consume consecutive N's into curr_n_frag
        while curr_nt == "N":
            curr_n_frag += curr_nt
            if pos >= n:
                curr_nt = ""  # perl: shift returns undef -> loop ends
                break
            curr_nt = seq[pos]
            pos += 1

        # non-N run
        while curr_nt != "N" and pos < n:
            curr_frag += curr_nt
            curr_nt = seq[pos]
            pos += 1

        # use always last nt, also "N"
        if pos >= n and curr_nt:
            curr_frag += curr_nt

        if len(curr_n_frag) <= max_n:
            idx = len(seq_frags) - 1 if seq_frags else 0
            if not seq_frags:
                seq_frags.append("")
            seq_frags[idx] += curr_n_frag + curr_frag
        else:
            seq_frags.append(curr_n_frag)
            if len(curr_frag) > 0:
                seq_frags.append(curr_frag)

        # carry a single trailing N over to the next iteration
        curr_n_frag = curr_nt if curr_nt == "N" else ""
        curr_frag = ""

    # sanity check: length preservation (perl dies otherwise)
    total = sum(len(f) for f in seq_frags)
    if total != len(seq):
        raise ValueError(
            f"split error! Different length after splitting! ({total} != {len(seq)})"
        )
    return seq_frags


# --------------------------------------------------------------------------
# port of splitLengthShift()
# --------------------------------------------------------------------------


def split_length_shift(
    seq_frags_per_seq: list[list[str]],
    win_size: int,
    win_shift: int,
    max_n: int,
    min_seq_length: int,
) -> dict[str, str]:
    """Window fragments; returns ``{key: sequence}`` keyed ``SEQ{i}#s#e#+``."""
    used: dict[str, str] = {}
    shift_abs = 0
    if win_size > 0:
        shift_abs = math.floor((win_size / 100) * win_shift)
        shift_abs = max(1, shift_abs)
        shift_abs = min(shift_abs, win_size)

    n_re = re.compile(rf"N{{{max_n},}}")

    for seq_idx, frags in enumerate(seq_frags_per_seq, start=1):
        pos_abs_end = 0
        pos_abs_start = 0

        for seq_frag in frags:
            pos_abs_end += len(seq_frag)
            pos_abs_start = pos_abs_end - len(seq_frag) + 1

            if len(seq_frag) < min_seq_length:
                continue
            if n_re.search(seq_frag):
                continue

            # strip leading/trailing N's (leading N count cues absolute pos)
            start_cue = 0
            m = re.match(r"^(N+)", seq_frag)
            if m:
                start_cue = len(m.group(1))
                seq_frag = seq_frag[start_cue:]
            seq_frag = re.sub(r"N+$", "", seq_frag)

            start_idx = 0
            used_len = len(seq_frag)

            while True:
                if win_size:
                    overlap = win_size - shift_abs
                    special_len = win_size * 0.1

                    if len(seq_frag) <= win_size:
                        # case 0: fragment between min_seq_length and winSize
                        used_len = len(seq_frag)
                    elif len(seq_frag) - start_idx <= win_size * 0.5:
                        # case 1: last fragment very short
                        used_len = max(min_seq_length, int(win_size * 0.6))
                        start_idx = len(seq_frag) - used_len
                    elif (
                        len(seq_frag) - start_idx - overlap <= shift_abs + special_len
                    ):
                        # case 2: last fragment within +-10% tolerance
                        used_len = max(win_size, len(seq_frag) - start_idx - overlap)
                        start_idx = len(seq_frag) - used_len
                    else:
                        # case 5: take just winSize
                        used_len = win_size

                curr_seq = seq_frag[start_idx : start_idx + used_len]
                abs_start = pos_abs_start + start_cue + start_idx
                abs_end = pos_abs_start + start_idx + len(curr_seq) - 1
                key = f"{SEQPREFIX}{seq_idx}#{abs_start}#{abs_end}"
                used[key + "#+"] = curr_seq

                start_idx += shift_abs
                if not (start_idx - shift_abs + used_len < len(seq_frag)):
                    break

    return used


# --------------------------------------------------------------------------
# port of genomeLocations()
# --------------------------------------------------------------------------

_GENOME_LOC_RE = re.compile(r"GENOME_LOC\s+(\S+\.chr\S+:\d+-\d+:\S+)")
_CHR_RE = re.compile(r"chr(\S+)[:_](\d+)[-_](\d+)")
_STRAND_SUFFIX_RE = re.compile(r"chr\S+[:_]\d+[-_]\d+[:_](\S+)")
_STRAND_EQ_RE = re.compile(r"strand=([+-])")
_GENOME_PREFIX_RE = re.compile(r"(\S+)[\._]chr\S+[:_]\d+[-_]\d+")


def genome_location(record: FastaRecord) -> str:
    m = _GENOME_LOC_RE.search(record.header)
    if m:
        return m.group(1)

    s = (record.id + " " + record.header).lower()

    loc = "MISS"
    m = _CHR_RE.search(s)
    if m:
        chr_, start_s, end_s = m.group(1), int(m.group(2)), int(m.group(3))
        strand = "+" if start_s <= end_s else "-"
        if start_s > end_s:
            start_s, end_s = end_s, start_s

        m2 = _STRAND_SUFFIX_RE.search(s)
        if m2:
            strand = m2.group(1)
        m3 = _STRAND_EQ_RE.search(s)
        if m3 and start_s <= end_s:
            strand = m3.group(1)

        genome = "undef"
        m4 = _GENOME_PREFIX_RE.search(s)
        if m4:
            genome = m4.group(1)

        loc = f"{genome}.chr{chr_}:{start_s}-{end_s}:{strand}"
    return loc


# --------------------------------------------------------------------------
# port of makeCol()
# --------------------------------------------------------------------------


def make_col(path: Path) -> None:
    """Reformat a whitespace-separated file into aligned columns (in place)."""
    lines = path.read_text().splitlines()
    rows = [line.split() for line in lines if line.strip()]
    if not rows:
        return
    max_col = max(len(r) for r in rows)
    col_len = [0] * max_col
    for row in rows:
        for ci, cell in enumerate(row):
            col_len[ci] = max(col_len[ci], len(cell))

    with open(path, "w") as out:
        for row in rows:
            for ci in range(len(row)):
                out.write(f"{row[ci]:<{col_len[ci] + 2}}")
            out.write("\n")


# --------------------------------------------------------------------------
# main entry point
# --------------------------------------------------------------------------


def _fragment_sort_key(key: str) -> tuple:
    """Sort like the perl wrappers: seq idx, then start position, then string."""
    m1 = re.match(rf"^{SEQPREFIX}(\d+)#", key)
    seq_idx = int(m1.group(1)) if m1 else 0
    m2 = re.search(rf"[^#]+#(\d+)", key)
    start = int(m2.group(1)) if m2 else 0
    return (seq_idx, start, key)


def run_preprocess(
    input_fasta: Path | str,
    outdir: Path | str,
    params: PreprocessParams | None = None,
) -> PreprocessResult:
    """Run the preprocessing stage; returns the fragment table."""
    params = params or PreprocessParams()
    outdir = ensure_dir(Path(outdir))

    records = read_fasta_file(input_fasta, make_unique=True)
    if not records:
        raise ValueError(f"No sequences found in {input_fasta}")

    # duplicate-id check like the perl read_fasta_file
    seen: dict[str, str] = {}
    for rec in records:
        if rec.id in seen and seen[rec.id] != rec.seq:
            raise ValueError(
                f"multiple sequence id '{rec.id}' with different sequences"
            )
        seen[rec.id] = rec.seq

    # 1) mask-split
    split_n: list[list[str]] = [
        split_masked(rec.seq, params.max_n_stretch) for rec in records
    ]

    # 2) windowing
    used_frags = split_length_shift(
        split_n,
        params.max_length,
        params.win_shift,
        params.max_n_stretch,
        params.min_seq_length,
    )

    # 3) kept fragments, sorted like the perl wrappers
    keep_sorted = sorted(used_frags.keys(), key=_fragment_sort_key)

    fragments: list[Fragment] = []
    frag_id = 1
    for key in keep_sorted:
        m = re.match(rf"^{SEQPREFIX}(\d+)#", key)
        seq_idx = int(m.group(1))
        rec = records[seq_idx - 1]
        parts = key.split("#")
        start, end = int(parts[1]), int(parts[2])
        fragments.append(
            Fragment(
                frag_id=str(frag_id),
                key=key,
                seq_idx=seq_idx,
                seq_id=rec.id,
                header=rec.header,
                start=start,
                end=end,
                seq=used_frags[key],
            )
        )
        frag_id += 1

    # 4) write data.* files
    _write_frags(outdir, records, used_frags, fragments)

    # 5) write orig/scan/locations/masked-list files
    locations = [genome_location(rec) for rec in records]
    _write_files(outdir, records, split_n, locations, params)

    stats = {
        "input seqs": len(records),
        "fragments (after removing masked regions)": sum(len(f) for f in split_n),
        "fragments (after using windows/shift)": len(used_frags),
        "kept fragments": len(fragments),
    }
    log.info(
        "preprocess: %d input seqs -> %d fragments (win=%d, shift=%d%%, min_len=%d)",
        len(records),
        len(fragments),
        params.max_length,
        params.win_shift,
        params.min_seq_length,
    )
    return PreprocessResult(fragments=fragments, records=records, outdir=outdir, stats=stats)


def _write_frags(
    outdir: Path,
    records: list[FastaRecord],
    used_frags: dict[str, str],
    fragments: list[Fragment],
) -> None:
    """Port of writeFrags(): data.names / data.fasta / data.lens / data.map."""
    with (
        open(outdir / "data.names", "w") as na,
        open(outdir / "data.fasta", "w") as seqs,
        open(outdir / "data.lens", "w") as lens,
        open(outdir / "data.map", "w") as fmap,
    ):
        for frag in fragments:
            head = (
                f"{frag.frag_id} {frag.key} ORIGID {frag.seq_id} "
                f"ORIGHEAD {frag.header}"
            )
            na.write(head + "\n")
            seqs.write(">" + head + "\n")
            seqs.write(frag.seq + "\n")
            # meta info (e.g. #SHAPE lines) only when fragment is unsplit
            rec = records[frag.seq_idx - 1]
            for tag, value in rec.meta.items():
                if len(frag.seq) == len(value):
                    seqs.write(f"{value} {tag}\n")
            lens.write(f"{len(frag.seq)}\n")
            fmap.write(f"{frag.frag_id} {frag.key}\n")

    # all fragments (before window filtering), sorted by key
    all_sorted = sorted(used_frags.keys(), key=_fragment_sort_key)
    with open(outdir / "data.fasta.all_frags", "w") as im:
        for key in all_sorted:
            m = re.match(rf"^{SEQPREFIX}(\d+)#", key)
            idx = int(m.group(1))
            rec = records[idx - 1]
            im.write(f">{key} ORIGID {rec.id} ORIGHEAD {rec.header}\n")
            im.write(used_frags[key] + "\n")


def _write_files(
    outdir: Path,
    records: list[FastaRecord],
    split_n: list[list[str]],
    locations: list[str],
    params: PreprocessParams,
) -> None:
    """Port of writeFiles(): orig.fasta / data.fasta.scan / data.locations /
    fragments.splitMasked.list."""
    with (
        open(outdir / "orig.fasta", "w") as fa,
        open(outdir / "data.fasta.scan", "w") as sc,
        open(outdir / "data.locations", "w") as loc,
        open(outdir / "fragments.splitMasked.list", "w") as fr,
    ):
        for idx, rec in enumerate(records, start=1):
            head = f">{rec.id} {rec.header}".rstrip()
            fa.write(head + "\n" + rec.seq + "\n")
            for tag, value in rec.meta.items():
                fa.write(f"{value} {tag}\n")

            sc.write(
                f">{SEQPREFIX}{idx} ORIGID {rec.id} ORIGHEAD {rec.header}\n"
                f"{rec.seq}\n"
            )
            loc.write(f"{SEQPREFIX}{idx} {locations[idx - 1]}\n")

            pos_abs_end = 0
            pos_abs_start = 0
            n_re = re.compile(rf"N{{{params.max_n_stretch},}}")
            for seq_frag in split_n[idx - 1]:
                pos_abs_end += len(seq_frag)
                pos_abs_start = pos_abs_end - len(seq_frag) + 1
                if len(seq_frag) < params.min_seq_length:
                    fr.write(
                        f"{SEQPREFIX}{idx}#{pos_abs_start}#{pos_abs_end} "
                        f"SMALLER_THAN_{params.min_seq_length}_NT\n"
                    )
                    continue
                if n_re.search(seq_frag):
                    fr.write(
                        f"{SEQPREFIX}{idx}#{pos_abs_start}#{pos_abs_end} "
                        f"MASKED_FRAGMENT\n"
                    )
                    continue
                fr.write(
                    f"{SEQPREFIX}{idx}#{pos_abs_start}#{pos_abs_end} USED_FRAGMENT\n"
                )

    make_col(outdir / "fragments.splitMasked.list")