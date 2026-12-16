"""NSPDK stages — ports of ``NSPDK_sparseVect.pl`` and
``NSPDK_candidateClusters.pl`` (graphclust-wrappers) on top of the ``NSPDK``
binary (Neighborhood Subgraph Pairwise Distance Kernel, Costa & De Grave 2010).

Stage 1 — :func:`sparse_vect`
    Explicit sparse feature encoding of the gSpan graphs::

        NSPDK -R {rad} -D {dist} -gt DIRECTED -fg {group.gspan} -of

    writes ``{group.gspan}.feature_bin`` (one sparse vector per ``t #``
    sequence header — *not* per window/subgraph), which becomes
    ``data.svector``.

Stage 2 — :func:`candidate_clusters`
    Global feature indexing + dense-center detection for one clustering round::

        NSPDK -R {rad} -D {dist} [-no-cache] -rs {ci} -fsb data.svector.{ci} \
            -bl {blacklist} -ensf {ensf} [-oc] [-usn] -msb {msb} \
            -knn {knn} -ss {num_clusters} -nhf {nhf} -mi {mi} -fcs 1

    produces, for round ``ci``:

    * ``data.svector.{ci}.fast_cluster`` — one line per candidate cluster:
      the center's fragment index followed by **all** other fragment indices
      sorted by descending kernel similarity;
    * ``data.svector.{ci}.fast_cluster_sim`` — one line per candidate cluster:
      all ``id1:id2:score`` kernel similarities between the center and its
      ``knn - 1`` nearest neighbours (``knn*(knn-1)/2`` triples);
    * ``data.svector.blacklist.{ci}`` — the blacklist actually used.

Faithful-port notes (reference:
``reference/GraphClust-1/galaxy_wrappers/NSPDK/``):

* the ``blacklist`` file passed as tool argument is **dead code** in the
  original (``$bl_list`` is immediately overwritten); the round blacklist is
  always recomputed internally — empty for round 1, or derived from the
  previous round's soft partition (``makeBlacklist``) for round >= 2;
* for round >= 2 the number of hash functions ``nhf`` (and the dense-region
  overlap ``mi``) are increased by their step size if the previous round found
  few/no clusters; when both are at maximum and no clusters were found, the
  original script aborts with perl's ``last`` outside a loop (a fatal error —
  the Galaxy job fails).  This port instead returns a *not started* result so
  the pipeline can stop iterating gracefully (the printed intent, "No new
  iteration is started!", is unchanged);
* fragment indices are 1-based positions in ``data.fasta`` / ``data.names``
  and match the svector vector order (verified: NSPDK emits one vector per
  ``t #`` header, and the gSpan encoder emits exactly one per sequence);
* NSPDK is deterministic for a fixed ``-rs`` seed (verified byte-identical
  across repeated runs);
* two Galaxy-tool-only debug/resume features are intentionally not ported:
  the ``data.svector.blacklist.{ci}.special`` override (a manual blacklist
  that replaces the computed one, never created by the workflows) and the
  ``data.svector.fast_cluster.{ci}.DONE`` marker (job-retry resume — the
  pipeline handles resumability at stage level instead).
"""

from __future__ import annotations

import bz2
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from graphclust2.utils import ensure_dir, log, run_cmd

_BZ2_MAGIC = b"BZh"


# ---------------------------------------------------------------------------
# parameters
# ---------------------------------------------------------------------------


@dataclass
class NspdkParams:
    """NSPDK kernel/clustering parameters (GraphClust-2 workflow defaults)."""

    max_rad: int = 3  # -R
    max_dist_relations: int = 3  # -D
    knn: int = 10  # -knn (neighbours kept per candidate cluster)
    ensf: int = 5  # -ensf excess neighbour size factor
    nhf: int = 500  # -nhf number of hash functions
    nhf_max: int = 1000  # max nhf for iterative rounds
    nhf_step: int = 25  # nhf increase per iterative round
    num_clusters: int = 100  # -ss maximum number of centers
    no_cache: bool = True  # -no-cache (minimize memory)
    usn: bool = True  # -usn weight centers by shared neighbourhood
    oc: bool = True  # -oc output clusters
    hit_blacklist_overlap: float = 0.2  # blacklist overlap cutoff (round >= 2)
    nspdk_bin: str = "NSPDK"


# ---------------------------------------------------------------------------
# stage 1: sparse feature vectors
# ---------------------------------------------------------------------------


def _is_bz2(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(3) == _BZ2_MAGIC


def _decompress_to(src: Path, dst: Path) -> None:
    if _is_bz2(src):
        with bz2.open(src, "rb") as fin, open(dst, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    else:
        shutil.copyfile(src, dst)


def count_fasta_sequences(fasta_path: str | Path) -> int:
    """Number of ``>`` records in a fasta file (cheap header-only count)."""
    n = 0
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def sparse_vect(
    gspan_path: str | Path,
    out_svector: str | Path,
    params: NspdkParams,
    workdir: str | Path,
    data_fasta: str | Path | None = None,
    force: bool = False,
) -> Path:
    """Port of ``NSPDK_sparseVect.pl`` — build the sparse feature encoding.

    ``gspan_path`` may be bzip2-compressed (the pipeline stores group gspan
    files as ``*.bz2``); it is decompressed to ``{workdir}/group.gspan``
    first.  The resulting ``{workdir}/group.gspan.feature_bin`` is moved to
    ``out_svector``.  ``data_fasta`` is only used for the sequence-count
    sanity check (the original script dies on <= 2 sequences).

    Resume: an existing non-empty ``out_svector`` short-circuits the stage
    (pass ``force=True`` to redo it).
    """
    out_svector = Path(out_svector)
    if not force and out_svector.exists() and out_svector.stat().st_size > 0:
        log.info("sparse_vect: %s exists — skipping (use force to redo)",
                 out_svector.name)
        return out_svector

    workdir = ensure_dir(workdir)
    gspan = workdir / "group.gspan"
    _decompress_to(Path(gspan_path), gspan)

    if data_fasta is not None:
        num_seqs = count_fasta_sequences(data_fasta)
        log.info("Number of sequences in data.fasta: %d", num_seqs)
        if num_seqs <= 2:
            raise RuntimeError(
                f"Fasta file {data_fasta} contains only {num_seqs} sequences! Exit..."
            )

    cmd = [
        params.nspdk_bin,
        "-R", str(params.max_rad),
        "-D", str(params.max_dist_relations),
        "-gt", "DIRECTED",
        "-fg", str(gspan),
        "-of",
    ]
    run_cmd(cmd, cwd=workdir)

    feature_bin = gspan.with_name(gspan.name + ".feature_bin")
    if not feature_bin.exists():
        raise RuntimeError(f"NSPDK did not write {feature_bin} — NSPDK not working")
    out = Path(out_svector)
    ensure_dir(out.parent)
    shutil.move(str(feature_bin), str(out))
    # the wrapper also removes the (optional) text feature file
    text_feature = gspan.with_name(gspan.name + ".feature")
    if text_feature.exists():
        text_feature.unlink()
    gspan.unlink(missing_ok=True)
    return out


# ---------------------------------------------------------------------------
# fragment / partition file readers
# ---------------------------------------------------------------------------


@dataclass
class Fragment:
    """Port of the perl fragment hash (``str2frag``)."""

    seqid: str
    start: int
    stop: int
    strand: str
    key: str
    value: int | None = None  # 1-based fragment index (from data.names)

    @property
    def length(self) -> int:
        return self.stop - self.start + 1


_FRAG_KEY_RE = re.compile(r"^(\S+)#(\d+)#(\d+)#(\S)$")


def str2frag(s: str) -> Fragment:
    """Parse a fragment key like ``SEQ1#5#15#+`` (port of ``str2frag``)."""
    s = re.sub(r"\s+", "", s)
    parts = s.split("#")
    if len(parts) != 4:
        raise ValueError(
            f"Wrong fragment key format! see: {s} - "
            "Expected 'SEQ1#5#15#+' Exit..."
        )
    m = _FRAG_KEY_RE.match(s)
    if not m:
        raise ValueError(f"Wrong fragment key format! see: {s}")
    return Fragment(
        seqid=parts[0],
        start=int(parts[1]),
        stop=int(parts[2]),
        strand=parts[3],
        key=s,
    )


def read_fragments(names_path: str | Path) -> list[Fragment]:
    """Port of ``read_fragments`` — ``data.names`` lines ``VALUE KEY ...``.

    Result is sorted by SEQID (string comparison, like perl ``cmp``) because
    :func:`fragment_overlap` relies on that order.
    """
    frags: list[Fragment] = []
    with open(names_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            ent = line.split()
            if len(ent) < 2:
                raise ValueError("Wrong fragment hash format! Exit...")
            frag = str2frag(ent[1])
            frag.value = int(ent[0])
            frags.append(frag)
    frags.sort(key=lambda f: f.seqid)
    return frags


def read_partition(part_path: str | Path) -> list[list[str]]:
    """Port of ``read_partition`` — whitespace-delimited lines as field lists."""
    part: list[list[str]] = []
    with open(part_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            part.append(line.split())
    return part


# ---------------------------------------------------------------------------
# fragment overlap (blacklist construction)
# ---------------------------------------------------------------------------


def fragment_overlap(
    fh1: list[Fragment],
    fh2: list[Fragment],
    ol_cutoff: float,
    ignore_strand: bool,
) -> list[list[object]]:
    """Port of ``fragment_overlap`` — overlapping fragment pairs.

    Both lists are sorted by SEQID (as in the original, which sorts the
    caller's arrays in place) and scanned with two moving pointers; per f1
    only the f2 fragments of the same SEQID whose start lies before f1's end
    are checked (the inner loop breaks once f2 starts after f1 ends).

    Returns ``[f1_index, f2_index, overlap_ratio]`` triples; indices refer to
    the (sorted) input lists.  The overlap ratio is rounded to two decimals
    (perl ``sprintf "%.2f"``) *before* the cutoff comparison — the original
    compares the rounded string, so e.g. 0.19999 counts as 0.20 and passes a
    0.2 cutoff.
    """
    fh1 = sorted(fh1, key=lambda f: f.seqid)
    fh2 = sorted(fh2, key=lambda f: f.seqid)

    overlaps: list[list[object]] = []
    f2_start = 0
    f2_end = 0

    for f1 in range(len(fh1)):
        if f2_start >= len(fh2) or fh1[f1].seqid < fh2[f2_start].seqid:
            continue

        if fh1[f1].seqid >= fh2[f2_start].seqid:
            # advance to the first f2 with SEQID >= f1's SEQID
            while (
                f2_start < len(fh2)
                and fh1[f1].seqid != fh2[f2_start].seqid
                and fh1[f1].seqid > fh2[f2_start].seqid
            ):
                f2_start += 1

            f2_end = f2_start
            if f2_start >= len(fh2) or fh1[f1].seqid < fh2[f2_start].seqid:
                continue

            # extend to the last f2 with the same SEQID
            while (
                f2_end < len(fh2) - 1
                and fh1[f1].seqid == fh2[f2_end + 1].seqid
            ):
                f2_end += 1

            # sort the range by fragment start position
            f2_keys = sorted(range(f2_start, f2_end + 1), key=lambda i: fh2[i].start)
        else:
            f2_keys = []

        for f2 in f2_keys:
            if fh1[f1] is fh2[f2]:
                continue  # same object (pointer equality in perl)
            if not ignore_strand and fh1[f1].strand != fh2[f2].strand:
                continue

            start1, start2 = fh1[f1].start, fh2[f2].start
            end1, end2 = fh1[f1].stop, fh2[f2].stop

            if end2 < start1:
                continue  # f2 entirely before f1
            if end1 < start2:
                break  # f2 after f1; range is start-sorted -> no more overlaps

            len1 = end1 - start1 + 1
            len2 = end2 - start2 + 1
            left = start2 - start1
            right = end1 - end2
            overlap_len = (abs(len1 + len2) - abs(left) - abs(right)) / 2

            ol_ref_len = min(len1, len2)
            # perl: $overlap_ratio = sprintf("%.2f", ratio); then compares
            # the *string* numerically against the cutoff
            overlap_ratio = float(f"{overlap_len / ol_ref_len:.2f}")
            if overlap_ratio < ol_cutoff:
                continue
            overlaps.append([f1, f2, overlap_ratio])

    return overlaps


def make_blacklist(
    data_names: str | Path,
    final_partition_soft: str | Path,
    bl_min_ol: float,
    out_path: str | Path,
) -> list[int]:
    """Port of ``makeBlacklist`` — fragments overlapping previous-round hits.

    Reads the soft partition of the previous round (CollectResults ``final_soft``
    output: one hit fragment key per line in field 0), finds all data fragments
    overlapping those hits by at least ``bl_min_ol`` (relative to the *shorter*
    fragment; strand ignored), and writes their 1-based indices sorted
    numerically.  Returns the blacklist as a sorted list of ints.
    """
    frags_data = read_fragments(data_names)
    final_part = read_partition(final_partition_soft)

    # NOTE: perl's fragment_overlap() sorts $fragsDATA *in place*, so the
    # overlap indices refer to the SEQID-sorted array — read_fragments()
    # already returns it sorted.
    final_hits = [row[0] for row in final_part if row]
    frags_hits = [str2frag(k) for k in final_hits]
    frags_hits.sort(key=lambda f: f.seqid)

    # "we blacklist for all hits fragments on reverse strand of hit as well"
    overlaps = fragment_overlap(frags_hits, frags_data, bl_min_ol, ignore_strand=True)

    # perl: @uniq_bl = unique(...); sort { $a <=> $b } — numeric ascending
    blacklist = sorted({frags_data[ol[1]].value for ol in overlaps})
    out = Path(out_path)
    ensure_dir(out.parent)
    out.write_text("".join(f"{k}\n" for k in blacklist))
    log.info("blacklist size (infernal hits) for blacklist file %s: %d", out, len(blacklist))
    return blacklist


def found_clusters(final_partition_soft: str | Path, last_round: int) -> list[str]:
    """Port of ``foundClusters`` — cluster ids ``last_round.N`` in the soft
    partition (field 3), numerically sorted."""
    clusters: set[str] = set()
    pat = re.compile(rf"^{last_round}\.(\d+)$")
    for row in read_partition(final_partition_soft):
        if len(row) > 3:
            m = pat.match(row[3])
            if m:
                clusters.add(m.group(1))
    return sorted(clusters, key=int)


# ---------------------------------------------------------------------------
# stage 2: candidate clusters
# ---------------------------------------------------------------------------


@dataclass
class CandidateClustersResult:
    """Outcome of one :func:`candidate_clusters` round."""

    ci: int
    workdir: Path
    fast_cluster: Path | None = None
    fast_cluster_sim: Path | None = None
    blacklist: Path | None = None
    num_candidates: int = 0
    mi: int = 0
    nhf: int = 0
    msb: str = "1"
    started: bool = True
    stop_reason: str = ""


def _concat_svectors(svectors: Sequence[Path], out: Path) -> None:
    """Emulate ``ls [0-9]**.gspan | sort -n -t '.' -k 1 | xargs cat`` —
    concatenate svector files ordered by the leading number of their name."""

    def sort_key(p: Path) -> tuple[int, str]:
        m = re.match(r"(\d+)", p.name)
        return (int(m.group(1)) if m else 0, p.name)

    with open(out, "wb") as fout:
        for p in sorted(svectors, key=sort_key):
            with open(p, "rb") as fin:
                shutil.copyfileobj(fin, fout)


def candidate_clusters(
    data_fasta: str | Path,
    data_names: str | Path,
    svector: str | Path | Sequence[str | Path],
    params: NspdkParams,
    workdir: str | Path,
    ci: int = 1,
    final_partition_soft: str | Path | None = None,
    fast_cluster_last_round: str | Path | None = None,
    force: bool = False,
) -> CandidateClustersResult:
    """Port of ``NSPDK_candidateClusters.pl`` for a single clustering round.

    Parameters
    ----------
    data_fasta, data_names
        Preprocessing outputs (fragment sequences / index-to-fragment mapping).
    svector
        Sparse feature vectors from :func:`sparse_vect` (a list is concatenated
        in numeric filename order, like the Galaxy wrapper does with multiple
        svector inputs).
    ci
        Round number (1-based).  For ``ci > 1`` the previous round's soft
        partition (``final_partition_soft``, CollectResults ``final_soft``
        output) and fast cluster file (``fast_cluster_last_round``) are needed
        for blacklist construction and adaptive parameters.
    force
        Redo the NSPDK dense-center detection even when this round's
        ``data.svector.{ci}.fast_cluster`` / ``_sim`` outputs already exist
        (resume otherwise reuses them — NSPDK 9.2 is slow and not fully
        deterministic, so a completed round is never recomputed silently).
    """
    workdir = ensure_dir(workdir)
    result = CandidateClustersResult(ci=ci, workdir=workdir)

    num_seqs = count_fasta_sequences(data_fasta)
    if num_seqs <= 2:
        raise RuntimeError(
            f"Fasta file {data_fasta} contains only {num_seqs} sequences! Exit..."
        )

    # --- build the round's svector ---------------------------------------
    svector_file = workdir / "data.svector"
    if isinstance(svector, (str, Path)):
        if Path(svector).resolve() != svector_file.resolve():
            shutil.copyfile(svector, svector_file)
    else:
        _concat_svectors([Path(p) for p in svector], svector_file)

    # --- round >= 2: adaptive parameters + blacklist ----------------------
    mi_max = int(params.knn // 2)
    mi_step = max(1, int(mi_max // 5))
    mi = 0
    nhf = params.nhf

    if ci > 1:
        if final_partition_soft is None:
            raise ValueError(
                f"candidate_clusters: round {ci} requires final_partition_soft "
                "(previous round's soft partition)"
            )
        clusters_last_round = found_clusters(final_partition_soft, ci - 1)
        center_last_round = 0
        if fast_cluster_last_round is not None and Path(fast_cluster_last_round).exists():
            with open(fast_cluster_last_round) as fh:
                center_last_round = sum(1 for line in fh if line.strip())
        log.info(
            "Models found in last round: %d (centers last round: %d)",
            len(clusters_last_round),
            center_last_round,
        )

        tr1 = 0
        if (
            center_last_round <= params.num_clusters / 2
            and mi + mi_step <= mi_max
            and mi_step > 0
        ):
            mi += mi_step
            log.info("Too few dense centers found in last round! Set new overlap of dense regions: %d", mi)
        elif not clusters_last_round:
            tr1 += 1

        if (
            len(clusters_last_round) <= center_last_round * (3 / 5)
            and nhf + params.nhf_step <= params.nhf_max
            and params.nhf_step > 0
        ):
            nhf += params.nhf_step
            log.info("Only few clusters found in last round! Set new number of hash functions: %d", nhf)
        elif not clusters_last_round:
            tr1 += 1

        if tr1 >= 2:
            reason = (
                "No cluster found in last round! Dense region overlap and number "
                "of hash functions is at maximum! (mi=%d, nhf=%d) No new iteration "
                "is started!" % (mi, nhf)
            )
            log.warning(reason)
            result.started = False
            result.stop_reason = reason
            result.mi, result.nhf = mi, nhf
            return result

        blacklist_file = workdir / f"data.svector.blacklist.{ci}"
        hits_file = workdir / f"round.{ci - 1}.hits"
        make_blacklist(data_names, final_partition_soft, params.hit_blacklist_overlap, hits_file)
        shutil.copyfile(hits_file, blacklist_file)
    else:
        blacklist_file = workdir / f"data.svector.blacklist.{ci}"
        blacklist_file.write_text("")  # blacklist.no_model (empty)

    result.blacklist = blacklist_file

    # --- resume: cached NSPDK outputs from a prior run ---------------------
    # NSPDK 9.2's dense-center detection is neither fast nor fully
    # deterministic (multi-threaded hash computation; occasional
    # "double free or corruption" aborts), so a completed round is cached
    # and reused instead of re-running: both outputs present and non-empty
    # means the previous NSPDK invocation finished.
    fc = workdir / f"data.svector.{ci}.fast_cluster"
    fcs = workdir / f"data.svector.{ci}.fast_cluster_sim"
    if (
        not force
        and fc.exists() and fcs.exists()
        and fc.stat().st_size > 0 and fcs.stat().st_size > 0
    ):
        result.fast_cluster = fc
        result.fast_cluster_sim = fcs
        with open(fc) as fh:
            result.num_candidates = sum(1 for line in fh if line.strip())
        log.info(
            "Round %d: NSPDK outputs cached — skipping dense-center "
            "detection (%d candidate cluster(s))",
            ci, result.num_candidates,
        )
        return result

    # --- skip if too few sequences left -----------------------------------
    bl_entries = {
        line.strip() for line in blacklist_file.read_text().splitlines() if line.strip()
    }
    blacklist_curr_size = len(bl_entries)
    log.info("FINAL blacklist size for round %d: %d", ci, blacklist_curr_size)
    num_seqs_left = num_seqs - blacklist_curr_size
    log.info("num of seqs = %d, blacklist_curr_size = %d", num_seqs, blacklist_curr_size)
    if num_seqs_left < 2:
        reason = (
            f"...only {num_seqs_left} sequences left for clustering. "
            "Skip all following iterations!"
        )
        log.warning(reason)
        result.started = False
        result.stop_reason = reason
        result.mi, result.nhf = mi, nhf
        return result

    # --- NSPDK dense-center detection -------------------------------------
    fsb = workdir / f"data.svector.{ci}"
    if fsb.exists() or fsb.is_symlink():
        fsb.unlink()
    try:
        fsb.symlink_to("data.svector")
    except OSError:  # pragma: no cover - fallback for filesystems w/o symlinks
        shutil.copyfile(svector_file, fsb)

    if num_seqs_left > 1000:
        msb = f"{1000 / num_seqs_left:.4f}"  # perl: sprintf("%.4f", ...)
        if float(msb) < 0.0001:
            msb = "0.0001"
        log.info("use msb %s (num seqs left:%d binsize:1000)", msb, num_seqs_left)
    else:
        msb = "1"
    result.msb = msb
    result.mi, result.nhf = mi, nhf

    cmd = [params.nspdk_bin, "-R", str(params.max_rad), "-D", str(params.max_dist_relations)]
    if params.no_cache:
        cmd.append("-no-cache")
    cmd += [
        "-rs", str(ci),
        "-fsb", str(fsb),
        "-bl", str(blacklist_file),
        "-ensf", str(params.ensf),
    ]
    if params.oc:
        cmd.append("-oc")
    if params.usn:
        cmd.append("-usn")
    cmd += [
        "-msb", msb,
        "-knn", str(params.knn),
        "-ss", str(params.num_clusters),
        "-nhf", str(nhf),
        "-mi", str(mi),
        "-fcs", "1",
    ]
    run_cmd(cmd, cwd=workdir)
    # the original removes the -fsb symlink again after the run
    fsb.unlink(missing_ok=True)

    result.fast_cluster = workdir / f"data.svector.{ci}.fast_cluster"
    result.fast_cluster_sim = workdir / f"data.svector.{ci}.fast_cluster_sim"
    for p in (result.fast_cluster, result.fast_cluster_sim):
        if not p.exists():
            raise RuntimeError(f"NSPDK did not write expected output {p}")
    with open(result.fast_cluster) as fh:
        result.num_candidates = sum(1 for line in fh if line.strip())
    log.info(
        "Round %d: %d candidate clusters (nhf=%d, mi=%d, msb=%s)",
        ci, result.num_candidates, nhf, mi, msb,
    )
    return result


# ---------------------------------------------------------------------------
# output readers (used by the pgma/preMlocarna stage)
# ---------------------------------------------------------------------------


def read_fast_cluster(path: str | Path) -> list[list[str]]:
    """``data.svector.{ci}.fast_cluster`` — one list of fragment indices per
    candidate cluster (field 0 = center, then all fragments by descending
    similarity)."""
    rows: list[list[str]] = []
    with open(path) as fh:
        for line in fh:
            if line.strip():
                rows.append(line.split())
    return rows


def read_fast_cluster_sim(path: str | Path) -> list[list[str]]:
    """``data.svector.{ci}.fast_cluster_sim`` — one list of ``id:id:score``
    triples per candidate cluster (all pairs among center + knn-1 neighbours)."""
    rows: list[list[str]] = []
    with open(path) as fh:
        for line in fh:
            if line.strip():
                rows.append(line.split())
    return rows


def parse_sim_triple(triple: str) -> tuple[int, int, float]:
    """``id1:id2:score`` -> (id1, id2, score)."""
    id1, id2, score = triple.split(":")
    return int(id1), int(id2), float(score)