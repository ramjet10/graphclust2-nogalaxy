"""Per-cluster preparation for the LocARNA model step — port of
``newpreMlocarna.pl`` (Galaxy tool ``pgma_graphclust``).

For every candidate cluster produced by :mod:`graphclust2.stages.nspdk`
(``data.svector.{ci}.fast_cluster`` / ``..._sim``) this stage

1. extracts the cluster's k-nearest-neighbour fragment ids
   (``center.ids``) and its ``3*knn`` extension (``center.ids.ext``),
2. writes the corresponding FASTA subsets (``center.fa``, ``center.fa.ext``,
   ``model.tree.fa``) plus the fragment-key map (``center.frags``),
3. turns the cluster similarity line into a ``knn x knn`` kernel matrix
   (``matrix.kernel``),
4. replaces the similarity of overlapping fragment pairs (overlap ratio
   >= 0.1, ignoring strand) with half of the minimal matrix value and
   reformats the matrix to fixed-width columns (``matrix.kernel.ol`` →
   copied to ``matrix.tree``),
5. builds the WPGMA guide tree from that matrix (``tree``, see
   :mod:`graphclust2.stages.tree`),
6. merges overlapping fragments of the extension set into single sequences
   and writes the per-cluster cmfinder input (``cmfinder.fa``).

Reference: ``reference/GraphClust-1/galaxy_wrappers/PrepareForMlocarna/
newpreMlocarna.pl`` (invoked as ``newpreMlocarna.pl CI fast_cluster
fasta_data fast_cluster_sim data_map knn``).

Fidelity notes
--------------
* perl's ``split(" ", $line)`` (single-space pattern) collapses whitespace
  runs and strips leading/trailing empties — identical to Python's
  ``str.split()``, which is used throughout.
* ids are *not* made unique here (the perl script calls ``read_fasta_file``
  without the ``make_unique`` flag); duplicate ids with differing sequences
  are fatal, like in the original.
* ``matrix_blacklist_overlap_frags`` is called with ``ol_cutoff=0.1`` and
  ``prec=6`` (i.e. ``sprintf "%1.6f"``), matching the Galaxy tool.
* ``mergeFrags`` is called with a single argument in the original; its
  ``$del`` parameter is undefined, so the black-list deletion branch never
  runs (perl 5.32 tolerates ``@{$undef}`` as empty).  The port skips it.
* the ``makeCol`` column alignment pads *every* column (including the last)
  to ``max_token_length + 2`` — the expected ``matrix.tree`` test files
  carry those trailing spaces.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from ..formats.fasta import read_fasta_file
from ..utils import log
from .nspdk import Fragment, fragment_overlap, read_fragments, str2frag
from .tree import matrix_to_tree, perl_num

# ---------------------------------------------------------------------------
# perl-style FASTA lookup tables
# ---------------------------------------------------------------------------


@dataclass
class FastaTables:
    """Perl's ``read_fasta_file`` return value: ``(\\%fasta, \\@order,
    \\%header, \\%meta)``."""

    seqs: dict[str, str]
    order: list[str]
    headers: dict[str, str]
    meta: dict[str, dict[str, str]] = field(default_factory=dict)


def load_fasta_tables(path: str | Path) -> FastaTables:
    """Read a FASTA file without id uniquification (perl default).

    Duplicate ids are only tolerated when the sequences are identical;
    otherwise the original ``die``s, which this port mirrors.
    """
    records = read_fasta_file(path, make_unique=False)
    seqs: dict[str, str] = {}
    headers: dict[str, str] = {}
    meta: dict[str, dict[str, str]] = {}
    order: list[str] = []
    for rec in records:
        if rec.id in seqs and seqs[rec.id] != rec.seq:
            raise ValueError(
                f"ERROR in read_fasta_file: multiple sequence id '{rec.id}', "
                "consider using function read_fasta_with_nonunique_headers "
                "instead of read_fasta_file"
            )
        seqs[rec.id] = rec.seq
        headers[rec.id] = rec.header
        meta[rec.id] = dict(rec.meta)
        order.append(rec.id)
    return FastaTables(seqs=seqs, order=order, headers=headers, meta=meta)


# ---------------------------------------------------------------------------
# numeric helpers (perl "<=>" semantics)
# ---------------------------------------------------------------------------

_NUM_PREFIX_RE = re.compile(r"^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)")


def perl_numeric(s: str) -> float:
    """Numeric value perl extracts from a string (``"7abc"`` -> ``7``)."""
    m = _NUM_PREFIX_RE.match(s.strip())
    return float(m.group(1)) if m else 0.0


def numeric_sorted(items: Sequence[str]) -> list[str]:
    """``sort { $a <=> $b }`` — numeric order, stable for equal values."""
    return sorted(items, key=perl_numeric)


# ---------------------------------------------------------------------------
# readSubset / writeSet / writeSubsetFrags / writeSubsetFasta
# ---------------------------------------------------------------------------


def read_subset(file: str | Path, sub_idx: int, max_rank: int | None = None) -> list[str]:
    """Port of ``readSubset`` — 1-based line ``sub_idx``, first ``max_rank``
    fields (``None``/``0`` -> whole line)."""
    fields: list[str] = []
    with open(file) as fh:
        for idx, line in enumerate(fh, start=1):
            if idx != sub_idx:
                continue
            fields = line.rstrip("\n").split()  # perl: chomp + split(" ")
            break
    if not fields:
        print(f"readSubset :: File {file} contains less than {sub_idx} lines! ")
        return fields
    if not max_rank:
        max_rank = -1
    if max_rank == -1 or max_rank > len(fields):
        max_rank = len(fields)
    return fields[:max_rank]


def write_set(ids: Sequence[str], out_path: str | Path) -> None:
    """Port of ``writeSet`` — ids on one line, original (unsorted) order."""
    Path(out_path).write_text(" ".join(ids) + "\n")


_FRAG_EXTRACT_RE = re.compile(r"(SEQ\d+#\d+#\d+#.)\s*.*$")


def write_subset_frags(
    tables: FastaTables, ids: Sequence[str], out_path: str | Path, seqprefix: str = "SEQ"
) -> None:
    """Port of ``writeSubsetFrags`` — ``{id} {frag-key}`` lines, numerically
    sorted.  Fatal if an id is missing or not at its own position (the
    fragment index must equal its 1-based position in ``data.fasta``)."""
    rx = re.compile(re.escape(seqprefix) + r"\d+#\d+#\d+#.")
    lines: list[str] = []
    for key in numeric_sorted(ids):
        if key not in tables.seqs:
            raise ValueError(f"Error! Seq-ID {key} does not exist in fasta! Exit...")
        pos = int(perl_numeric(key)) - 1
        if not (0 <= pos < len(tables.order)) or perl_numeric(
            tables.order[pos]
        ) != perl_numeric(key):
            raise ValueError(f"Error! Seq-ID {key} is not at pos {key} in fasta! Exit...")
        head = tables.headers[key]
        m = rx.search(head)
        if not m:
            raise ValueError(
                f"FASTA header wrong! Fragment key ({seqprefix}) (eg. "
                f"'SEQ123#45#67#+')  not found in header {head}! Exit..."
            )
        lines.append(f"{key} {m.group(0).rstrip()}\n")
    Path(out_path).write_text("".join(lines))


def write_subset_fasta(
    tables: FastaTables,
    ids: Sequence[str],
    out_path: str | Path,
    info: bool = False,
) -> None:
    """Port of ``writeSubsetFasta`` — FASTA subset, numerically sorted ids.

    With ``info`` the ``#FS``/``#S`` meta annotations (if present) are
    appended as ``{value} #TAG`` lines, like the original.
    """
    lines: list[str] = []
    for key in numeric_sorted(ids):
        if key not in tables.seqs:
            raise ValueError(f"Error! Seq-ID {key} does not exist in fasta! Exit...")
        lines.append(f">{key} {tables.headers[key]}\n")
        lines.append(f"{tables.seqs[key]}\n")
        if info:
            meta = tables.meta.get(key, {})
            if "#FS" in meta:
                lines.append(f"{meta['#FS']} #FS\n")
            if "#S" in meta:
                lines.append(f"{meta['#S']} #S\n")
    Path(out_path).write_text("".join(lines))


# ---------------------------------------------------------------------------
# sim2matrix
# ---------------------------------------------------------------------------


def sim2matrix(sim_text: str, ids: Sequence[str]) -> list[list[str]]:
    """Port of ``sim2matrix`` — ``id1:id2:score`` triples -> ``knn x knn``
    string matrix.

    Columns/rows follow the *numerically sorted* fragment ids; the diagonal
    is ``0`` (not 1).  Values are kept as they appear in the similarity file.
    """
    lines = sim_text.splitlines()
    if not lines:
        raise ValueError("Sim matrix line has incorrect number of entries! found 0")
    ent = lines[0].split()
    knn = len(ids)
    expected = knn * (knn - 1) // 2
    if len(ent) != expected:
        raise ValueError(
            f"Sim matrix line has incorrect number of entries! Expected "
            f"{expected} found {len(ent)} Exit..."
        )

    new_order = numeric_sorted(ids)
    id2col = {new_order[pos - 1]: pos - 1 for pos in range(1, len(new_order) + 1)}

    matrix: list[list[str]] = [[""] * knn for _ in range(knn)]
    for e in ent:
        v0, v1, score = e.split(":")
        matrix[id2col[v0]][id2col[v1]] = score
        matrix[id2col[v1]][id2col[v0]] = score
    for i in range(knn):
        matrix[i][i] = "0"
    return matrix


# ---------------------------------------------------------------------------
# matrix_blacklist_overlap_frags (+ makeCol)
# ---------------------------------------------------------------------------


def make_col(text: str) -> str:
    """Port of ``makeCol`` — rewrite a space-separated matrix with fixed-width
    columns (each column padded to its longest token + 2 spaces, trailing
    padding included)."""
    cont = [line.split() for line in text.splitlines()]
    if not cont:
        return text
    max_col = max(len(t) for t in cont)
    lens = [0] * max_col
    for t in cont:
        for ci in range(min(max_col, len(t))):
            lens[ci] = max(lens[ci], len(t[ci]))
    out: list[str] = []
    for t in cont:
        out.append("".join(f"{tok:<{lens[ci] + 2}}" for ci, tok in enumerate(t)))
    return "".join(line + "\n" for line in out)


def matrix_blacklist_overlap_frags(
    matrix: list[list[str]],
    ids: Sequence[str],
    frags: list[Fragment],
    ol_cutoff: float = 0.1,
    prec: int = 6,
) -> str:
    """Port of ``matrix_blacklist_overlap_frags``.

    Pairs of fragments whose genomic overlap ratio (shortest-fragment
    reference, rounded to 2 decimals like :func:`graphclust2.stages.nspdk
    .fragment_overlap`) reaches ``ol_cutoff`` get their matrix entry replaced
    by ``matrix_min/2`` where ``matrix_min`` is the minimal non-zero matrix
    value (forced to 0 when ``0 < matrix_min < 1``, i.e. for kernel
    similarities).  All other entries are formatted with ``%1.{prec}f``.
    The result is column-aligned via :func:`make_col`.

    ``ids`` are the matrix row/column fragment ids (in any order — they are
    sorted numerically); ``frags`` is the fragment list from ``data.map``.
    """
    id2frag = {f.value: f for f in frags}
    ids_matrix = numeric_sorted(ids)
    matrix_frags = [id2frag[int(i)] for i in ids_matrix]
    # overlap computation needs SEQID-sorted order (fragment_overlap sorts
    # stably, so indices refer to this order)
    matrix_frags.sort(key=lambda f: f.seqid)
    ols = fragment_overlap(matrix_frags, matrix_frags, ol_cutoff, True)

    id_ols: dict[str, float] = {}
    for o0, o1, ratio in ols:
        id_ols[f"{matrix_frags[o0].value}#{matrix_frags[o1].value}"] = ratio

    # minimal non-zero matrix value
    matrix_min = 10**10
    for row in matrix:
        for v in row:
            fv = float(v)
            if fv < matrix_min and fv != 0:
                matrix_min = fv
    if 0 < matrix_min < 1:
        matrix_min = 0.0
    blacklist_value = matrix_min - abs(matrix_min / 2)

    new_rows: list[str] = []
    for row_idx, row in enumerate(matrix):
        new_row: list[str] = []
        for col_idx, v in enumerate(row):
            fwd = f"{ids_matrix[row_idx]}#{ids_matrix[col_idx]}"
            rev = f"{ids_matrix[col_idx]}#{ids_matrix[row_idx]}"
            if fwd in id_ols or rev in id_ols:
                new_row.append(perl_num(blacklist_value))
            else:
                new_row.append(f"{float(v):.{prec}f}")
        new_rows.append(" ".join(new_row))
    return make_col("\n".join(new_rows) + "\n")


# ---------------------------------------------------------------------------
# mergeFrags
# ---------------------------------------------------------------------------

_MERGE_KEY_RE = re.compile(r"\s*(\S+#\d+#\d+#\S)\s*")
_ORIGID_RE = re.compile(r"(ORIGID.*)$")


@dataclass
class MFragment:
    """Fragment record used while merging (perl's anonymous hash in
    ``mergeFrags``)."""

    seqid: str
    start: int
    stop: int
    strand: str
    key: str
    fragid: str
    seq: str
    merged: str
    merged_str: str
    orighead: str


def merge_frags(tables: FastaTables) -> FastaTables:
    """Port of ``mergeFrags`` — merge fragments of the same sequence that
    overlap (ratio >= 0.1, strand-aware) into single sequences.

    Returns tables whose ids are ``{orig_id}.1``, sequences the merged
    sequence and headers ``{KEY} MERGED {MERGED_STR} {ORIGHEAD}``.  The
    original is called without its second (``$del``) argument, so the
    black-list deletion branch is skipped.
    """
    frags: dict[str, MFragment] = {}
    for id_ in tables.order:
        header = tables.headers[id_]
        m = _MERGE_KEY_RE.search(header)
        if not m:
            # perl would pass a stale/undef $1 to str2frag and die on the
            # fragment-key format check
            raise ValueError(
                f"Wrong fragment key format! Fragment key not found in header {header}"
            )
        frag = str2frag(m.group(1))
        m_orig = _ORIGID_RE.search(header)
        frags[id_] = MFragment(
            seqid=frag.seqid,
            start=frag.start,
            stop=frag.stop,
            strand=frag.strand,
            key=frag.key,
            fragid=id_,
            seq=tables.seqs[id_],
            merged=frag.key,
            merged_str=f"{id_}:{frag.key}",
            orighead=m_orig.group(1) if m_orig else "",
        )

    # $del is undefined in the caller -> deletion branch never runs
    olmap: dict[str, dict[str, MFragment]] = {}
    for f in sorted(frags.values(), key=lambda f: f.seqid):
        olmap.setdefault(f.seqid, {})[f.fragid] = f

    new_frags: list[MFragment] = []
    for seq in olmap:
        while olmap[seq]:
            fr = sorted(olmap[seq].values(), key=lambda f: f.start)
            # fragment_overlap re-sorts stably by SEQID; since all frags in
            # olmap[seq] share the SEQID, returned indices refer to `fr`
            ols = fragment_overlap([fr[0]], fr, 0.1, False)
            for o0, o1, _ratio in ols:
                f0, f1 = fr[o0], fr[o1]
                old0_stop = f0.stop
                old0_len = len(f0.seq)

                f0.start = min(f0.start, f1.start)
                f0.stop = max(f0.stop, f1.stop)
                f0.key = f"{f0.seqid}#{f0.start}#{f0.stop}#{f0.strand}"
                del olmap[seq][f1.fragid]

                if f0.strand == "+":
                    f0.seq = f0.seq[: f1.start - f0.start] + f1.seq
                else:
                    off = old0_stop - f1.start + 1
                    length = old0_len - (old0_stop - f1.start) - 1
                    f0.seq = f1.seq + f0.seq[off : off + length]
                f0.merged_str += f";{f1.fragid}:{f1.merged}"

            if not ols:
                del olmap[seq][fr[0].fragid]
                fr[0].fragid = fr[0].fragid + ".1"
                new_frags.append(fr[0])

    new_seqs = {nf.fragid: nf.seq for nf in new_frags}
    new_heads = {
        nf.fragid: f"{nf.key} MERGED {nf.merged_str} {nf.orighead}" for nf in new_frags
    }
    return FastaTables(
        seqs=new_seqs,
        order=[nf.fragid for nf in new_frags],
        headers=new_heads,
        meta={},
    )


# ---------------------------------------------------------------------------
# main driver
# ---------------------------------------------------------------------------


def run_pre_mlocarna(
    fast_cluster: str | Path,
    data_fasta: str | Path,
    fast_cluster_sim: str | Path,
    data_map: str | Path,
    knn: int,
    ci: int = 1,
    cluster_dir: str | Path = "CLUSTER",
    force: bool = False,
) -> Path:
    """Port of the ``newpreMlocarna.pl`` main loop.

    Parameters
    ----------
    fast_cluster:
        ``data.svector.{ci}.fast_cluster`` (candidate clusters).
    data_fasta:
        ``data.fasta`` (fragment sequences; index == position).
    fast_cluster_sim:
        ``data.svector.{ci}.fast_cluster_sim`` (similarity triples).
    data_map:
        ``data.map`` (``{id} {frag-key}`` lines).
    knn:
        Number of nearest neighbours (must match the candidateClusters run).
    ci:
        Current iteration number (prefix of the output file names).
    cluster_dir:
        Output directory (``CLUSTER`` in the original).
    force
        Redo the preparation even when a cluster's artifacts already exist.

    Returns the cluster directory.

    Resume: a cluster is skipped when its last artifact
    ``{ci}.{i}.cmfinder.fa`` exists and is non-empty (all earlier artifacts
    are written before it), so interrupted or repeated runs never rewrite
    completed clusters — unless ``force=True``.
    """
    cluster_dir = Path(cluster_dir)
    cluster_dir.mkdir(parents=True, exist_ok=True)

    tables = load_fasta_tables(data_fasta)

    # real number of dense clusters found by nspdk (awk 'NF' | wc -l)
    with open(fast_cluster) as fh:
        num_clusters = sum(1 for line in fh if line.strip())

    frags_map = read_fragments(data_map)

    for i in range(1, num_clusters + 1):
        clus = f"{ci}.{i}"

        def p(name: str) -> Path:
            return cluster_dir / f"{clus}.{name}"

        # resume: cmfinder.fa is the last artifact written per cluster —
        # its presence (non-empty) means every earlier artifact exists too
        cmfinder_fa = p("cmfinder.fa")
        if (
            not force
            and cmfinder_fa.exists()
            and cmfinder_fa.stat().st_size > 0
        ):
            log.info("preMlocarna: cluster %s already prepared — skipping",
                     clus)
            continue

        ids = read_subset(fast_cluster, i, knn)
        write_set(ids, p("center.ids"))
        write_subset_frags(tables, ids, p("center.frags"), "SEQ")
        write_subset_fasta(tables, ids, p("center.fa"), info=True)

        ids_ext = read_subset(fast_cluster, i, knn * 3)
        write_set(ids_ext, p("center.ids.ext"))
        write_subset_fasta(tables, ids_ext, p("center.fa.ext"), info=True)

        fa_center = load_fasta_tables(p("center.fa"))
        write_subset_fasta(fa_center, ids, p("model.tree.fa"), info=True)

        knn_sim = read_subset(fast_cluster_sim, i)
        p("center.sim").write_text(" ".join(knn_sim) + "\n")
        p("pp.DONE").touch()

        ids_knn = read_subset(p("center.ids"), 1)
        names = numeric_sorted(ids_knn)
        p("names").write_text("".join(f"{n}\n" for n in names))

        matrix = sim2matrix(p("center.sim").read_text(), ids_knn)
        kernel_text = "".join(" ".join(row) + "\n" for row in matrix)
        p("matrix.kernel").write_text(kernel_text)

        ol_text = matrix_blacklist_overlap_frags(matrix, ids_knn, frags_map, 0.1, 6)
        p("matrix.kernel.ol").write_text(ol_text)
        p("matrix.tree").write_text(ol_text)  # cp kernel.ol matrix.tree

        tree = matrix_to_tree(ol_text, list(names))
        p("tree").write_text(tree)
        if not p("tree").exists():
            raise FileNotFoundError(f"No tree file found ({p('tree')})! Exit...")

        ids_ext_knn = read_subset(p("center.ids.ext"), 1)
        fa_ext = load_fasta_tables(p("center.fa.ext"))
        merged = merge_frags(fa_ext)
        write_subset_fasta(merged, merged.order, p("cmfinder.fa"), info=True)

    return cluster_dir