"""RNAshapes-flavor gSpan encoding — port of ``fasta2shrep_gspan.pl``.

This is the *main* GraphClust flavor: instead of one fixed structure per
sequence (RNAfold flavor, see :mod:`graphclust2.stages.gspan`), RNAshapes
computes shape suboptimal structures per sliding window and each shape
("shrep") within the energy range becomes its own connected component in the
gSpan file.

Faithful port notes (reference: ``reference/GraphClust-1/galaxy_wrappers/
GSPAN/fasta2shrep_gspan.pl`` + ``reference/galaxytools/tools/GraphClust/GSPAN/
fasta2shrep_gspan.xml``):

* window list (e.g. ``40,150``) with relative shift (``30`` = 30% of window
  size, rounded down, min 1); windows larger than the sequence are dropped
  unless they are the only remaining window (the perl truncation rule);
* shape level per window from ``-t '3=0,5=80'``-style specs: level applies
  once ``min_length <= win_size`` (level 3 for window 40, level 5 for 150);
* RNAshapes is called once per (sequence, window size) with
  ``-o 1 -w {win} -W {shift} -c {rel} -t {level} -u``;
* output parser: window boundary lines ``<start> <end>``, echoed window
  sequence, shrep lines ``<db> (<energy>) <shape>`` (plus optional PROB /
  SHAPEPROB variants); at most ``-M`` shreps per window are kept (RNAshapes
  prints them best-energy-first);
* per sequence: ``t`` header, optional whole-sequence ``u`` graph
  (``-seq-graph-t``), then per window a ``w`` header and one ``s`` graph per
  shrep (backbone + pair edges + stacks), with ``STRUCT``/``SEQ`` appended to
  each shrep's header info;
* if a window size yields no shapes at all, a dummy 1-nt ``X`` sequence graph
  is emitted (perl's "no match shape" fallback).
"""

from __future__ import annotations

import re
import subprocess
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from graphclust2.formats.fasta import read_fasta_file
from graphclust2.stages.gspan import (
    _write_bz2,
    convert_seq_window,
    get_backbone_graph,
    get_shape_header,
    get_struct_graph,
)
from graphclust2.utils import ensure_dir, log

# perl: my $GSPAN_SEQ_MINLEN = 3;  sequences shorter than this are emitted
# without shape folding (sequence graph only).
GSPAN_SEQ_MINLEN = 3

# ---------------------------------------------------------------------------
# RNAshapes output line patterns (port of the regexes in
# convert_RNAshapes_output; order of checks matters!)
# ---------------------------------------------------------------------------
_WINLINE_RE = re.compile(r"^(\d+)\s+(\d+)$")
_SEQLINE_RE = re.compile(r"^(\S+)$")
_RESULTS_RE = re.compile(r"^Results for (\d+) iterations:$")
_NOTFOUND_RE = re.compile(r"^Shape\s+\S+\s+not found within energy range.*$")
# shrep with shape only:            "...  (-10.10)  [[]][]"
_SHP_SHAPE_RE = re.compile(r"^([\(\)\.]+)\s+\((\S+)\)\s+(\S+)$")
# shrep with structure probability: "...  (-10.60)  (0.7795360)  [[[[[]]]]]"
_SHP_PROB_RE = re.compile(r"^([\(\)\.]+)\s+\((\S+)\)\s+\((\S+)\)\s+(\S+)$")
# shrep with shape probability:     "...  (-10.60) 0.3000000 [[[[[]]]]]"
_SHP_SHPROB_RE = re.compile(r"^([\(\)\.]+)\s+\((\S+)\)\s+(\S+)\s+(\S+)$")
# shrep with both probabilities:    "...  (-10.60)  (0.7795360) 0.3000000 [[...]]"
_SHP_BOTH_RE = re.compile(r"^([\(\)\.]+)\s+\((\S+)\)\s+\((\S+)\)\s+(\S+)\s+(\S+)$")


# ---------------------------------------------------------------------------
# parameters
# ---------------------------------------------------------------------------


@dataclass
class RnaShapesGSpanParams:
    """Parameters for the RNAshapes-flavor gSpan stage.

    Mirrors the options of ``fasta2shrep_gspan.pl`` / its Galaxy wrapper.
    Defaults match ``fasta2shrep_gspan.xml`` (the GraphClust-2 main flavor).
    """

    # windowing
    windows: list[int] = field(default_factory=lambda: [40, 150])
    shift_percent: int | None = 30
    # RNAshapes energy range: exactly one of abs_energy (-e, kcal/mol) or
    # rel_energy (-c, % of MFE).  If neither is given the perl defaults to -c 10.
    abs_energy: float | None = None
    rel_energy: int | None = 20
    # shape level spec, e.g. "3" or "3=0,5=80" (level starts at min length)
    shape_levels: str = "3=0,5=80"
    max_shreps: int = 5  # -M (0 = keep all)
    ignore_unstable: bool = True  # -u
    structure_probs: bool = False  # -r
    sample_iterations: int = 0  # -i
    sample_min_length: int = 0  # --sample-len
    shape_probs: bool = False  # -q
    t_filter: float = 0  # -T (only with -q)
    match_shape: str = ""  # -m
    # graph emission
    seq_graph_t: bool = True  # -seq-graph-t (whole-sequence u graph)
    seq_graph_win: bool = False  # -seq-graph-win (per-window u graph)
    stacks: bool = True  # -stack
    cue: bool = False  # -cue (crop unpaired ends)
    abstr: bool = False  # -abstr (abstract structure graphs; unused by GraphClust)
    no_structure: bool = False  # -nostr
    # output organization
    group_size: int = 10000
    rnashapes_bin: str = "RNAshapes"


def parse_shape_levels(spec: str) -> tuple[list[int], bool]:
    """Parse the ``-t`` spec into ``(level_lens, change_shape_level)``.

    Port of lines 231-266 of ``fasta2shrep_gspan.pl``.  A plain integer (e.g.
    ``3``) fixes the level for all windows; a comma-separated ``level=minlen``
    list (e.g. ``3=0,5=80``) selects the level per window size.  ``level_lens``
    is indexed by ``level - 1`` and holds the start length (``-1`` = unused).
    """
    level_lens = [-1] * 5
    if re.match(r"^\d+$", spec):
        return level_lens, False
    change = True
    for idx, lev_len in enumerate(spec.split(","), start=1):
        if not re.match(r"^\d+=\d+$", lev_len):
            raise ValueError(
                f"Wrong -t format! Example: -t 3=0,4=100,5=200 (got '{lev_len}')"
            )
        level, minlen = lev_len.split("=")
        level, minlen = int(level), int(minlen)
        if idx == 1 and minlen != 0:
            raise ValueError(
                "Wrong -t format! First level given needs to be length 0! "
                "Example: -t 3=0,4=100,5=200"
            )
        if not 1 <= level <= 5:
            raise ValueError("Wrong -t format! Only level 1-5 allowed!")
        level_lens[level - 1] = minlen
    return level_lens, change


def select_shape_level(
    level_lens: list[int], change: bool, win_size: int, default_level: int
) -> int:
    """Choose the shape level for a window (port of lines 520-532)."""
    if not change:
        return default_level
    curr_t = 0
    for i in range(len(level_lens)):
        if level_lens[i] != -1 and level_lens[i] <= win_size:
            curr_t = i + 1
    return curr_t


# ---------------------------------------------------------------------------
# header construction
# ---------------------------------------------------------------------------


def _perl_num(v: float | int) -> str:
    """Stringify a number the way perl does (21.0 -> '21', 21.5 -> '21.5')."""
    if isinstance(v, int):
        return str(v)
    if v == int(v):
        return str(int(v))
    return str(v)


def get_graph_header_rnashapes(
    seq_id: str,
    seq_header: str,
    windows: list[int],
    shift: int | None,
    e: float | None,
    c: int | None,
    t: str | None,
    u: bool,
    r: bool,
    max_shreps: int,
    cue: bool,
    sample_iterations: int,
    sample_min_length: int,
    q: bool,
    t_filter: float,
    seq_len: int,
    no_structure: bool,
    global_folding: bool,
) -> str:
    """``t #`` sequence header (port of ``getGraphHeader`` in
    ``fasta2shrep_gspan.pl``)."""
    ret = f"t # SEQID {seq_id} "
    if seq_header is not None:
        ret += f"{seq_header} "
    ret += f"SEQLEN {seq_len} "

    if no_structure:
        return ret + "\n"

    ret += f"MAXWINSHREPS {max_shreps} "
    if cue:
        ret += "CUE 1 "
    ret += "RNASHAPES -w " + ",".join(str(w) for w in windows) + " "
    if not global_folding and shift:
        ret += f"-SHIFT%w {shift} "
    if not global_folding and not shift:
        ret += "-SHIFT 1 "
    if e is not None:
        ret += f"-e {e} "
    if c is not None:
        ret += f"-c {c} "
    if t is not None:
        ret += f"-t {t} "
    if u:
        ret += "-u 1 "
    if r:
        ret += "-r 1 "
    if not q and sample_iterations:
        ret += f"-i {sample_iterations} SAMPLE_LEN {sample_min_length}"
    if q:
        ret += "-q 1 "
    if q and t_filter is not None:
        ret += f"-T {t_filter}"
    return ret + "\n"


def get_window_header(
    graph_head: str,
    win_size: int,
    win_start: int,
    win_end: int,
    win_center: float,
    win_global_fold: bool,
    win_sample: int,
    used_t: int,
) -> str:
    """``w #`` window header (port of ``getWindowHeader``)."""
    head = re.sub(r"t # ", "", graph_head.rstrip("\n").rstrip("\r"), count=1)
    ret = f"w # {head} "
    ret += f"SHAPE_TYPE {used_t} "
    ret += f"GLOBALFOLD {int(bool(win_global_fold))} "
    ret += f"WSIZE {win_size} "
    ret += f"WSTART {win_start} "
    ret += f"WEND {win_end} "
    ret += f"WCENT {_perl_num(win_center)} "
    ret += f"WSAMPLE {win_sample} "
    return ret + "\n"


# ---------------------------------------------------------------------------
# RNAshapes invocation
# ---------------------------------------------------------------------------


def call_rnashapes(
    params: RnaShapesGSpanParams,
    seq_fasta: str,
    win_size: int,
    curr_shift: int,
    curr_t: int,
    seq_len: int,
) -> str:
    """Run RNAshapes for one sequence/window and return its stdout.

    Port of ``call_RNAshapes``.  Note the perl quirk: ``-W`` is only passed
    when the *global* ``-shift`` parameter was given (not when curr_shift was
    defaulted to 1).
    """
    e, c = params.abs_energy, params.rel_energy
    if e and c:
        raise ValueError(
            "ERROR in call_rnashapes: Give only one of the options -e or -c!"
        )
    cmd = [params.rnashapes_bin, "-o", "1"]
    if params.shape_probs:
        cmd += ["-q"]
        if params.shape_probs and params.t_filter:
            cmd += ["-T", _perl_num(params.t_filter)]
    cmd += ["-w", str(win_size)]
    if params.shift_percent:
        cmd += ["-W", str(curr_shift)]
    if e:
        cmd += ["-e", _perl_num(e)]
    if c:
        cmd += ["-c", str(c)]
    if curr_t:
        cmd += ["-t", str(curr_t)]
    if params.ignore_unstable and not params.sample_iterations:
        cmd += ["-u"]
    if params.structure_probs:
        cmd += ["-r"]
    if params.match_shape:
        cmd += ["-m", params.match_shape]
    if (
        not params.shape_probs
        and params.sample_iterations
        and win_size >= params.sample_min_length
        and (win_size <= seq_len or seq_len >= params.sample_min_length)
    ):
        cmd += ["-i", str(params.sample_iterations), "-A"]

    log.debug("RNAshapes call: %s", " ".join(cmd))
    proc = subprocess.run(
        cmd, input=seq_fasta, capture_output=True, text=True, check=True
    )
    return proc.stdout


def _single_fasta(seq_id: str, seq: str) -> str:
    """Mimic ``generate_single_fasta_from_sequence_X`` (T->U, sanitize)."""
    seq = seq.upper().translate(str.maketrans("T", "U"))
    seq = re.sub(r"[^AUCGN]", "N", seq)
    return f">{seq_id}\n{seq}\n"


def select_windows(
    params: RnaShapesGSpanParams, seq_len: int, no_structure_override: int
) -> tuple[bool, list[int], list[int]]:
    """Window-list selection (port of lines 425-440 of the perl).

    Returns ``(global_folding, windows, windows_used)`` where ``windows`` is
    the ``@WINDOWS`` list used in the ``t`` header and ``windows_used`` the
    (possibly truncated) per-sequence list folded below.
    """
    global_folding = not params.windows
    if global_folding or params.no_structure or no_structure_override:
        windows = [seq_len]
    else:
        windows = list(params.windows)

    windows_used = sorted(windows)
    for w_idx in range(len(windows_used)):
        if windows_used[w_idx] >= seq_len and windows_used[w_idx] > 1:
            if w_idx < len(windows_used) - 1:
                windows_used = windows_used[: w_idx + 1]
            break
    return global_folding, windows, windows_used


def window_shift_level(
    params: RnaShapesGSpanParams,
    win_size: int,
    level_lens: list[int],
    change_shape_level: bool,
) -> tuple[int, int]:
    """``(curr_shift, curr_t)`` for one window size (the relative-shift and
    shape-level lookup shared by the folding loop and the parallel prefetch).
    """
    curr_shift = 1
    if params.shift_percent:
        curr_shift = int((params.shift_percent / 100) * win_size)
        if not curr_shift:
            curr_shift = 1
    curr_t = select_shape_level(level_lens, change_shape_level, win_size, 3)
    return curr_shift, curr_t


# ---------------------------------------------------------------------------
# shrep -> gSpan conversion (port of convertShapeWindow, non-abstr path)
# ---------------------------------------------------------------------------


def convert_shape_window(
    win_shreps: list[list[str]],
    win_seq: str,
    win_size_real: int,
    win_start: int,
    curr_gi: int,
    win_head: str,
    cue: bool,
    stacks: bool,
    out_lines: list[str],
) -> int:
    """Emit one ``s`` connected component per shrep.  Returns the new gi."""
    for shrep in win_shreps:
        shrep_struct = shrep[0]
        crop_index_left = 0
        crop_index_right = len(shrep_struct) - 1

        if cue:
            crop_index_left = shrep_struct.find("(")
            crop_index_right = shrep_struct.rfind(")")
            if crop_index_left == -1:
                crop_index_left = 0
                crop_index_right = len(shrep_struct) - 1

        backbone = get_backbone_graph(
            win_seq, curr_gi, win_start, crop_index_left, crop_index_right
        )
        struct_lines, curr_gi = get_struct_graph(
            shrep_struct, curr_gi, win_size_real, stacks
        )

        crop_length = crop_index_right - crop_index_left + 1
        shrepheader_struct = shrep_struct[crop_index_left : crop_index_left + crop_length]
        shrepheader_seq = win_seq[crop_index_left : crop_index_left + crop_length]
        shrep.extend(["STRUCT", shrepheader_struct, "SEQ", shrepheader_seq])

        out_lines.append(get_shape_header(win_head, shrep).rstrip("\n"))
        out_lines.extend(backbone)
        if struct_lines:
            out_lines.extend(struct_lines)

    return curr_gi


# ---------------------------------------------------------------------------
# RNAshapes output parsing (port of convert_RNAshapes_output)
# ---------------------------------------------------------------------------


def convert_rnashapes_output(
    output: str,
    curr_gi: int,
    max_shreps: int,
    graph_head: str,
    win_size: int,
    seq_len: int,
    used_t: int,
    params: RnaShapesGSpanParams,
    out_lines: list[str],
) -> int:
    """Parse RNAshapes ``-o 1`` output and append gSpan lines.

    Returns ``curr_gi + 1`` exactly like the perl (the caller compares this to
    ``gi_old + 1`` to detect the "no shape found" fallback).
    """
    lines = output.split("\n")
    # omit first line: the echoed fasta header
    line_iter = iter(lines[1:])

    win_shreps: list[list[str]] = []
    win_start = 0
    win_end = 0
    win_seq = ""
    win_shrep_count = 0
    win_sample = 0
    winHead = ""
    win_globalFolding = False
    win_size_real = 0

    def flush_window() -> None:
        nonlocal curr_gi
        if not win_shreps:
            return
        out_lines.append(winHead.rstrip("\n"))

        # remove SHAPE="_" shreps if a sequence graph is already emitted
        if params.seq_graph_t:
            win_shreps[:] = [s for s in win_shreps if s[-1] != "_"]

        if params.seq_graph_win:
            u_lines, curr_gi = convert_seq_window(
                win_seq, win_size_real, win_start, curr_gi, winHead
            )
            out_lines.extend(u_lines)

        curr_gi = convert_shape_window(
            win_shreps,
            win_seq,
            win_size_real,
            win_start,
            curr_gi,
            winHead,
            params.cue,
            params.stacks,
            out_lines,
        )

    for line in line_iter:
        line = line.rstrip("\n").rstrip("\r")

        m = _WINLINE_RE.match(line)
        if m:
            flush_window()
            # set new window params
            win_shreps = []
            win_start = int(m.group(1))
            win_end = int(m.group(2))
            win_shrep_count = 0
            win_size_real = win_end - win_start + 1
            win_globalFolding = win_size_real >= seq_len
            win_center = win_start + (win_size_real + 1) / 2
            winHead = get_window_header(
                graph_head,
                win_size,
                win_start,
                win_end,
                win_center,
                win_globalFolding,
                win_sample,
                used_t,
            )
            continue

        if _SEQLINE_RE.match(line):
            win_seq = line.upper()
            continue

        m = _RESULTS_RE.match(line)
        if m:
            win_sample = int(m.group(1))
            continue

        if _NOTFOUND_RE.match(line):
            win_shreps = []
            continue

        def add_shrep(info: list[str]) -> None:
            nonlocal win_shrep_count
            if max_shreps and win_shrep_count >= max_shreps:
                return
            win_shreps.append(info)
            win_shrep_count += 1

        m = _SHP_SHAPE_RE.match(line)
        if m:
            add_shrep([m.group(1), "ENERGY", m.group(2), "SHAPE", m.group(3)])
            continue

        m = _SHP_PROB_RE.match(line)
        if m:
            add_shrep(
                [
                    m.group(1), "ENERGY", m.group(2), "PROB", m.group(3),
                    "SHAPE", m.group(4),
                ]
            )
            continue

        m = _SHP_SHPROB_RE.match(line)
        if m:
            add_shrep(
                [
                    m.group(1), "ENERGY", m.group(2), "SHAPEPROB", m.group(3),
                    "SHAPE", m.group(4),
                ]
            )
            continue

        m = _SHP_BOTH_RE.match(line)
        if m:
            add_shrep(
                [
                    m.group(1), "ENERGY", m.group(2), "PROB", m.group(3),
                    "SHAPEPROB", m.group(4), "SHAPE", m.group(5),
                ]
            )
            continue

        if not line:
            continue
        raise ValueError(f"Unexpected shape output format!\nline={line}\n\nExit...")

    # convert last window
    flush_window()

    return curr_gi + 1


# ---------------------------------------------------------------------------
# stage entry point
# ---------------------------------------------------------------------------


def run_gspan_rnashapes(
    fasta_file: str | Path,
    out_dir: str | Path,
    params: RnaShapesGSpanParams | None = None,
    prefix: str | None = None,
    force: bool = False,
    jobs: int = 1,
) -> list[Path]:
    """Encode RNAshapes shape suboptimal structures into grouped gSpan files.

    Port of the ``fasta2shrep_gspan.pl`` execution block.  Writes one
    bz2-compressed ``{group_idx}.group.gspan.bz2`` per ``group_size``
    sequences into ``out_dir`` and returns their paths.

    ``jobs > 1`` folds the independent per-(sequence, window) RNAshapes
    calls in a thread pool up front (all outputs held in memory until their
    sequence is converted) and consumes them in order — the gSpan output is
    byte-identical to the serial run.

    Resume: when all ``ceil(n/group_size)`` expected group files already
    exist and are non-empty, the stage short-circuits and returns them
    (pass ``force=True`` to redo).
    """
    params = params or RnaShapesGSpanParams()
    out_dir = ensure_dir(out_dir)

    records = read_fasta_file(fasta_file, make_unique=False)
    level_lens, change_shape_level = parse_shape_levels(params.shape_levels)

    e, c = params.abs_energy, params.rel_energy
    if e is None and c is None:
        c = 10  # perl default: neither -e nor -c given -> -c 10

    n_groups = (len(records) + params.group_size - 1) // params.group_size
    stem = f"{prefix}." if prefix else ""
    expected = [
        out_dir / f"{stem}{i}.group.gspan" for i in range(1, n_groups + 1)
    ]
    if not force and all(
        p.exists() and p.stat().st_size > 0 for p in expected
    ):
        log.info("gSpan (RNAshapes): %d group file(s) already present in %s "
                 "— skipping (use force to redo)", n_groups, out_dir)
        return expected

    log.info(
        "gSpan (RNAshapes): encoding %d sequences from %s", len(records), fasta_file
    )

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

    # ---- optional parallel RNAshapes prefetch ------------------------------
    # The per-(sequence, window) RNAshapes calls are independent of each other
    # and of the conversion loop, so with jobs > 1 they are folded up front in
    # a thread pool (outputs held in memory) and consumed in order below —
    # the gSpan output stays byte-identical to the serial run.
    futures: dict[tuple[int, int], Future] = {}
    pool: ThreadPoolExecutor | None = None
    if jobs > 1:
        pool = ThreadPoolExecutor(max_workers=jobs)
        for rec_i, rec in enumerate(records):
            seq_len = len(rec.seq)
            no_structure_override = 1 if seq_len < GSPAN_SEQ_MINLEN else 0
            _, _, windows_used = select_windows(
                params, seq_len, no_structure_override
            )
            struct_meta_keys = [k for k in rec.meta if "#FS" in k or "#S" in k]
            if (
                struct_meta_keys
                and not params.no_structure
                and not no_structure_override
            ):
                windows_used = []  # fixed structure given — no shape folding
            for w_idx, win_size in enumerate(windows_used):
                curr_shift, curr_t = window_shift_level(
                    params, win_size, level_lens, change_shape_level
                )
                seq_fasta = _single_fasta(rec.id, rec.seq)
                futures[(rec_i, w_idx)] = pool.submit(
                    call_rnashapes, params, seq_fasta, win_size,
                    curr_shift, curr_t, seq_len,
                )

    gspanno = 0
    try:
        for rec_i, rec in enumerate(records):
            gspanno += 1

            # group file rotation (port of the (GSPANNO-1) % groupsize logic)
            if (gspanno - 1) % params.group_size == 0:
                close_group()
                group_idx = (gspanno - 1) // params.group_size + 1
                stem = f"{group_idx}.group.gspan"
                if prefix:
                    stem = f"{prefix}.{stem}"
                current_path = out_dir / stem

            # read_fasta_file already splits the header like the perl
            # ($header =~ /(\S+)\s*([\S*\s*]*)/): id = first token, header = rest
            seq_id = rec.id
            seq_header = rec.header
            seq_len = len(rec.seq)
            seq = rec.seq

            no_structure_override = 1 if seq_len < GSPAN_SEQ_MINLEN else 0

            # window list (port of lines 425-440)
            global_folding, windows, windows_used = select_windows(
                params, seq_len, no_structure_override
            )
            windows_for_header = list(windows)  # @WINDOWS as used in the t header

            add_seq_graph_t = (
                params.seq_graph_t or bool(params.no_structure) or bool(no_structure_override)
            )

            graph_header = get_graph_header_rnashapes(
                seq_id,
                seq_header,
                windows_for_header,
                params.shift_percent,
                e,
                c,
                params.shape_levels,
                params.ignore_unstable,
                params.structure_probs,
                params.max_shreps,
                params.cue,
                params.sample_iterations,
                params.sample_min_length,
                params.shape_probs,
                params.t_filter,
                seq_len,
                params.no_structure or bool(no_structure_override),
                global_folding,
            )
            current_lines.append(graph_header.rstrip("\n"))

            gi = 0

            # whole-sequence unstructured graph (-seq-graph-t)
            if add_seq_graph_t:
                u_lines, gi = convert_seq_window(seq, seq_len, 1, gi, graph_header)
                current_lines.extend(u_lines)

            # fixed structure given via #FS/#S meta lines (LocARNA-style handling)
            struct_meta_keys = [k for k in rec.meta if "#FS" in k or "#S" in k]
            if struct_meta_keys and not params.no_structure and not no_structure_override:
                tag = "#FS" if "#FS" in rec.meta else "#S"
                shrep = [rec.meta[tag], "ENERGY", "0.00", "SHAPE", tag]
                gi = convert_shape_window(
                    [shrep], seq, seq_len, 1, gi, graph_header,
                    params.cue, params.stacks, current_lines,
                )
                windows_used = []  # no shape folding if we have a fixed structure

            # shape folding per window size
            for w_idx, win_size in enumerate(windows_used):
                curr_shift, curr_t = window_shift_level(
                    params, win_size, level_lens, change_shape_level
                )

                prefetched = futures.pop((rec_i, w_idx), None)
                if prefetched is not None:
                    output = prefetched.result()
                else:
                    seq_fasta = _single_fasta(seq_id, seq)
                    output = call_rnashapes(
                        params, seq_fasta, win_size, curr_shift, curr_t, seq_len
                    )

                gi_old = gi
                gi = convert_rnashapes_output(
                    output, gi, params.max_shreps, graph_header,
                    win_size, seq_len, curr_t, params, current_lines,
                )

                # no (match) shape found at all for this window size -> dummy graph
                if gi == gi_old + 1:
                    u_lines, gi = convert_seq_window("X", 1, 1, gi, graph_header)
                    current_lines.extend(u_lines)

        close_group()
    finally:
        if pool is not None:
            pool.shutdown()
    log.info("gSpan (RNAshapes): wrote %d group file(s) to %s", len(written), out_dir)
    return written