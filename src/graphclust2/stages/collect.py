"""Cluster collection & reporting — port of ``glob_res.pl`` + ``gc_res.pl``
(+ ``evaluation.py``) from the GraphClust Galaxy CollectResults tool.

This stage takes the per-candidate-cluster cmsearch tblouts (plus the
pre-MoLocarna model-tree FASTAs and the preprocessing ``FASTA/`` directory),
filters/redundancy-prunes the hits, builds soft / hard.best / hard.merged
partitions, merges redundant clusters, and writes the per-cluster result
files (``<idx>.cluster.{part,all,all.fa,top<N>.fa,stats}``,
``cluster.final.stats``), the evaluation files (``fullTab.tabular``,
``evaluation.txt``) and ``RESULTS.zip``.

Documented divergences from the Perl originals (all perl-nondeterminism or
features replaced by other pipeline stages):

* Perl iterates ``keys %hash`` in nondeterministic hash order for
  ``<idx>.cluster.part``, ``<idx>.cluster.all.fa`` and
  ``final_partition.used_cmsearch``; this port uses deterministic order
  (partition-file order / sorted keys).  Affected files are compared as
  sets/sorted in the tests.
* The old ``alignTopResults`` external R2R pipeline (mlocarna + RNAalifold +
  R-scape + ghostscript) is NOT ported — the top-5 FASTA is still written
  (``<idx>.cluster.top<N>.fa``), but the consensus diagrams are produced by
  the dedicated R2R stage (Phase 6) from the full cluster alignment.
* ``getTrueLocation``'s ``-``-strand branch uses ``$hit->{END}``, which is
  never set by ``str2frag`` (perl undef → 0); the bug is reproduced verbatim.
* ``evaluation.txt`` numbers may differ from the 2018 golden values: the
  golden was computed with scikit-learn 0.18.1 (notably AMI changed since).
  Tests assert structure/ranges, not bytes.
* The optional ``FASTA/intermediate.blast_clusters.N`` BLASTCLUST typing in
  ``getHitMap`` is omitted: the GraphClust-2 workflow never produces those
  files (cdhit is an unwired runtime value), so no hit is ever typed
  BLASTCLUST.
* ``addCdhitseqs.py`` (cd-hit post-processing) is skipped entirely.
"""

from __future__ import annotations

import re
import shutil
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from ..formats.fasta import read_fasta_file
from ..utils import ensure_dir, log
from .nspdk import Fragment, fragment_overlap, read_fragments, read_partition, str2frag
from .preprocess import make_col

__all__ = [
    "CollectParams",
    "CollectResult",
    "CMHit",
    "run_collection",
]

_DONE_MARKER = ".collect.done"

# perl string->number conversion: longest leading numeric prefix, else 0
_NUM_RE = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


def _pnum(s: object) -> float:
    """Perl-style string-to-number (``$str + 0`` / numeric comparison)."""
    if isinstance(s, (int, float)):
        return float(s)
    m = _NUM_RE.match(str(s))
    return float(m.group()) if m else 0.0


def _num_key(s: str) -> tuple[float, str]:
    """Deterministic stand-in for perl ``sort { $a <=> $b }`` on cluster
    names: numeric value, string as tie-break (perl tie order was hash order).
    """
    return (_pnum(s), s)


# ---------------------------------------------------------------------------
# parameters & results
# ---------------------------------------------------------------------------


@dataclass
class CollectParams:
    """Collection parameters; defaults are the GraphClust-2 1r workflow's
    tool_state values (merge_cluster_ol=0.66, merge_overlap=0.51,
    min_cluster_size=3, cm_min_bitscore=20, cm_max_eval=0.001,
    results_top_num=5, partition_type=hard.merged, bitscore cutoff)."""

    partition_type: int = 0          # 0 -> hard.merged, other -> soft
    cut_type: bool = False           # True -> E-value cutoff, False -> bitscore
    merge_cluster_ol: float = 0.66
    merge_overlap: float = 0.51
    min_cluster_size: int = 3
    cm_min_bitscore: float = 20.0
    cm_max_eval: float = 0.001
    cm_bitscore_sig: float = 1.0     # <1 -> sorted .scores side-file branch
    results_top_num: int = 5


@dataclass
class CollectResult:
    outdir: Path
    results_dir: Path
    final_stats: Path
    full_tab: Path
    final_soft: Path
    final_hard_best: Path
    final_hard_merged: Path
    final_used_cmsearch: Path
    final_overlap_matrix: Path
    final_overlap_map: Path
    combined_cm_out: Path
    evaluation: Path
    results_zip: Path
    cluster_all: dict[str, Path] = field(default_factory=dict)
    cluster_all_fa: dict[str, Path] = field(default_factory=dict)
    cluster_top_fa: dict[str, Path] = field(default_factory=dict)
    n_clusters: int = 0
    n_partition_hits: int = 0


@dataclass
class CMHit(Fragment):
    """A cmsearch hit: fragment coordinates plus bitscore/evalue (raw strings,
    as in the perl hit hash) and the originating candidate-cluster name
    ``R.I`` (perl ``NAME``)."""

    bitscore: str = "0"
    evalue: str = "-"
    name: str = ""


# ---------------------------------------------------------------------------
# port of read_CM_tabfile_ext (glob_res.pl:1129)
# ---------------------------------------------------------------------------


def _read_cm_tabfile(
    lines: Sequence[str],
    key: str,
    params: CollectParams,
    scores_file: Path | None = None,
) -> list[CMHit]:
    """Parse + filter one cmsearch tblout's lines.

    Port of ``read_CM_tabfile_ext``.  Fields (whitespace-split, like perl
    ``split(" ", $line)`` which is special-cased to split on any whitespace
    run): SEQID=[0], mdl-from=[5], mdl-to=[6], START=[7], STOP=[8],
    BITSCORE=[14], EVALUE=[15].  ``mdl-from > mdl-to`` marks a reverse-strand
    hit and swaps START/STOP (all hits are treated as + strand).

    ``cut_type`` truthy -> keep EVALUE <= cm_max_eval; otherwise keep
    BITSCORE >= cm_min_bitscore (or > 0 when the cutoff is 0).  With
    ``cm_bitscore_sig < 1`` the hits are additionally pre-sorted by bitscore
    desc and the scores are written to a ``.scores`` side file (the EVD
    fitting R script that consumes it is commented out in the original).
    """
    hits: list[CMHit] = []
    use_e_values = bool(params.cut_type)

    for line in lines:
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 16:
            continue
        strand = "+"
        start, stop = f[7], f[8]
        # swap start/stop for reverse-strand hits (mdl-from > mdl-to)
        if _pnum(f[5]) > _pnum(f[6]):
            strand = "-"
            start, stop = f[8], f[7]
        hits.append(
            CMHit(
                seqid=f[0],
                start=int(float(start)) if start else 0,
                stop=int(float(stop)) if stop else 0,
                strand=strand,
                key=f"{f[0]}#{start}#{stop}#{strand}",
                bitscore=f[14],
                evalue=f[15],
                name=key,
            )
        )

    if not hits:
        return []

    co = 0.0
    if not use_e_values and params.cm_bitscore_sig < 1:
        hits.sort(key=lambda h: -_pnum(h.bitscore))
        if scores_file is not None:
            scores_file.parent.mkdir(parents=True, exist_ok=True)
            scores_file.write_text("".join(h.bitscore + "\n" for h in hits))
        co = max(0.0, params.cm_min_bitscore)
    elif use_e_values:
        co = params.cm_max_eval
    else:
        co = params.cm_min_bitscore

    filtered: list[CMHit] = []
    for h in hits:
        if use_e_values:
            if _pnum(h.evalue) <= co:
                filtered.append(h)
        elif (co > 0 and _pnum(h.bitscore) >= co) or (
            co == 0 and _pnum(h.bitscore) > 0
        ):
            filtered.append(h)

    filtered.sort(key=lambda h: h.seqid)  # stable, like perl's cmp-sort
    return filtered


def _part2frags(rows: Sequence[list[str]]) -> list[CMHit]:
    """Port of ``part2frags`` — rebuild hit fragments from partition lines
    (``KEY BITSCORE EVALUE merge NAME idx``)."""
    frags: list[CMHit] = []
    for p in rows:
        f = str2frag(p[0])
        frags.append(
            CMHit(
                seqid=f.seqid,
                start=f.start,
                stop=f.stop,
                strand=f.strand,
                key=f.key,
                bitscore=p[1],
                evalue=p[2],
                name=p[4],
            )
        )
    frags.sort(key=lambda h: h.seqid)
    return frags


# ---------------------------------------------------------------------------
# port of filterClusters / get_clus2idx / write_partition
# ---------------------------------------------------------------------------


def _filter_clusters(
    partition: Sequence[CMHit],
    merge_map: dict[str, str],
    min_cluster_size: int,
) -> dict[str, str]:
    """Port of ``filterClusters`` — drop merged-parent clusters that end up
    with fewer than ``min_cluster_size`` hits."""
    parents = sorted(set(merge_map.values()), key=_num_key)
    filtered: dict[str, str] = {}
    for clus in parents:
        n = sum(
            1
            for h in partition
            if h.name in merge_map and merge_map[h.name] == clus
        )
        if n >= min_cluster_size:
            for k, v in merge_map.items():
                if v == clus:
                    filtered[k] = v
    return filtered


def _get_clus2idx(
    clus_meta: dict[str, tuple[int, int]],
    merge_map: dict[str, str],
) -> dict[str, int]:
    """Port of ``get_clus2idx`` — assign 1..N running numbers to final
    clusters, ordered by (round, index) of their member clusters."""
    keys = sorted(
        set(merge_map.values()),
        key=lambda k: (clus_meta[k][0], clus_meta[k][1], k),
    )
    merg2idx = {k: i + 1 for i, k in enumerate(keys)}
    return {k: merg2idx[v] for k, v in merge_map.items()}


def _write_partition(
    partition: Sequence[CMHit],
    clus2idx: dict[str, int],
    merge_map: dict[str, str],
    outfile: Path,
) -> None:
    """Port of ``write_partition`` — one line per hit, clustered and sorted
    by bitscore desc, then column-aligned with ``makeCol``."""
    clus = sorted({clus2idx[k] for k in merge_map}, key=_num_key)
    lines: list[str] = []
    for idx in clus:
        hits = [
            h for h in partition
            if h.name in clus2idx and clus2idx[h.name] == idx
        ]
        hits.sort(key=lambda h: -_pnum(h.bitscore))  # stable desc
        for h in hits:
            lines.append(
                " ".join(
                    [h.key, h.bitscore, h.evalue, merge_map[h.name],
                     h.name, str(clus2idx[h.name])]
                )
            )
    outfile.parent.mkdir(parents=True, exist_ok=True)
    outfile.write_text("".join(line + "\n" for line in lines))
    make_col(outfile)


# ---------------------------------------------------------------------------
# port of makeUniqueHits (glob_res.pl:1001)
# ---------------------------------------------------------------------------


def _make_unique_hits(
    hits: Sequence[CMHit],
    ol_cutoff: float,
) -> list[CMHit]:
    """Port of ``makeUniqueHits`` — remove redundant hits on the same SEQID.

    ``hits`` must be pre-sorted by SEQID.  A hit is dropped if it overlaps a
    strictly higher-scoring hit; among equal-scoring overlapping hits, only
    the one first in NAME order survives.
    """
    unique: list[CMHit] = []
    n = len(hits)
    i = 0
    while i < n:
        # group consecutive hits with the same SEQID
        j = i
        while j < n - 1 and hits[j].seqid == hits[j + 1].seqid:
            j += 1
        if j == i:
            unique.append(hits[i])
        else:
            group = list(hits[i : j + 1])
            for hit in group:
                ols = fragment_overlap([hit], group, ol_cutoff, False)
                if not ols:
                    unique.append(hit)
                    continue
                better = [
                    group[ol[1]] for ol in ols
                    if _pnum(group[ol[1]].bitscore) > _pnum(hit.bitscore)
                ]
                if better:
                    continue
                better = [
                    group[ol[1]] for ol in ols
                    if _pnum(group[ol[1]].bitscore) == _pnum(hit.bitscore)
                ]
                better.append(hit)
                better.sort(key=lambda h: h.name)
                if better[0].name == hit.name:
                    unique.append(hit)
        i = j + 1
    return unique


# ---------------------------------------------------------------------------
# port of do_overlap_matrix (glob_res.pl:383)
# ---------------------------------------------------------------------------


def _do_overlap_matrix(
    hitlists: dict[str, list[CMHit]],
    map_soft: dict[str, str],
    ol_file: Path,
    merge_map: dict[str, str],
    merge_ol: float,
    merge_cluster_ol: float,
) -> dict[str, str]:
    """Port of ``do_overlap_matrix`` — pairwise cluster-overlap matrix and
    greedy merge of redundant clusters (merges ``merge_map`` in place).

    For each cluster pair (i, j) the overlap ratio is the number of unique
    i-cluster hits that overlap at least one j-cluster hit, divided by the
    i-cluster's hit count.  Row ``i`` merges INTO column ``j``: pairs are
    processed by ratio desc, ``child = merge_map[i]`` is re-parented to
    ``parent = merge_map[j]``.
    """
    keys = sorted(map_soft.keys())  # perl: @keys = sort keys %$map_soft
    ol_map: dict[str, list] = {}

    rows = ["# MODEL " + " ".join(keys)]
    rows.append("MODEL CLASS " + " ".join("0" for _ in keys))

    for i, ki in enumerate(keys):
        ols: list[str] = []
        best_ol: list = [0, "0", "0", 0, 0]  # (ratio, ki, kj, ol, num)
        for j, kj in enumerate(keys):
            list_ols = fragment_overlap(hitlists[ki], hitlists[kj], merge_ol, False)
            # unique overlapping j-keys wrt i (hits may overlap each other);
            # perl iterates the overlaps sorted by ratio desc, first-seen wins
            uniq_j: dict[str, None] = {}
            uniq_i: dict[str, None] = {}
            for ol in sorted(list_ols, key=lambda o: -o[2]):
                ikey = hitlists[ki][ol[0]].key
                if ikey not in uniq_i:
                    uniq_j[hitlists[kj][ol[1]].key] = None
                    uniq_i[ikey] = None
            ol_count = len(uniq_j)
            num = len(hitlists[ki])
            if ol_count > 0 and num > 0:
                s = f"{ol_count / num:.1f}" + f"({ol_count}/{num})"
            else:
                s = "0"
            if i != j and num > 0 and (ol_count / num) > best_ol[0]:
                best_ol = [ol_count / num, ki, kj, ol_count, num]
            ols.append(s)
        if best_ol[0] >= merge_cluster_ol:
            ol_map[f"{best_ol[1]}#{best_ol[2]}"] = best_ol
        rows.append(ki + " 0 " + " ".join(ols))

    ol_file.parent.mkdir(parents=True, exist_ok=True)
    ol_file.write_text("".join(r + "\n" for r in rows))

    # merge pairs by overlap ratio desc (perl tie order was hash order;
    # insertion order of ol_map is deterministic here)
    for pair in sorted(ol_map, key=lambda p: -ol_map[p][0]):
        parent = merge_map[ol_map[pair][2]]
        child = merge_map[ol_map[pair][1]]
        if child == parent:
            continue
        # re-parent everything previously merged into `child`
        for old_child in list(merge_map):
            if merge_map[old_child] == child:
                merge_map[old_child] = parent
        merge_map[child] = parent

    merge_file = Path(str(ol_file) + ".merge_map")
    parents = sorted(set(merge_map.values()))
    with open(merge_file, "w") as fh:
        for par in parents:
            childs = sorted(k for k, v in merge_map.items() if v == par)
            fh.write(par + "\t" + " ".join(childs) + "\n")
    make_col(merge_file)
    return merge_map


# ---------------------------------------------------------------------------
# port of gc_res.pl — per-cluster result files
# ---------------------------------------------------------------------------

_ORIGID_RE = re.compile(r"ORIGID\s+(\S+)")


def _get_true_location(loc: str | None, seq: str, frag: Fragment) -> str:
    """Port of ``getTrueLocation`` — adjust a genomic location (``chr:from-to:strand``)
    by the hit's offset within the fragment.

    Returns ``loc`` unchanged if it contains ``MISS`` or if its span length
    does not equal ``len(seq)``.

    NOTE (reproduced verbatim): the ``-``-strand branch uses ``$hit->{END}``,
    which ``str2frag`` never sets — perl treats it as 0, so ``pos0 = pos1 - 1``.
    The golden test data is all + strand / all MISS, so this bug never fires.
    """
    if loc is None:
        loc = ""
    if "MISS" in loc:
        return loc
    ent = loc.split(":")
    if len(ent) < 3:
        return loc
    pos = ent[1].split("-")
    if len(pos) < 2:
        return loc
    pos0, pos1 = int(_pnum(pos[0])), int(_pnum(pos[1]))
    loc_len = abs(pos1 - pos0)
    if loc_len != len(seq):
        return loc
    new_strand = "+" if frag.strand == ent[2] else "-"
    if ent[2] == "+":
        pos0 = pos0 + frag.start - 1
        pos1 = pos0 + frag.stop - frag.start
    else:
        # perl bug: $hit->{END} is never set (undef -> 0)
        pos0 = pos1 - 0 - 1
        pos1 = pos0 + frag.stop - frag.start
    return f"{ent[0]}:{pos0}-{pos1}:{new_strand}"


def _write_cluster_fasta(
    keys: Sequence[str],
    clus_hits: dict[str, dict],
    seq_map: dict[str, str],
    hdr_map: dict[str, str],
    locations: dict[str, str],
    out_filename: Path,
) -> None:
    """Port of ``writeClusterFasta`` — FASTA of the cluster's hits.

    Header line: ``>SEQ_e_s_str RESULT <idx> SCORE <bitscore> EVALUE <eval>
    CLUSTER <orig_clus> LOC <loc> <scan-header>``; ``-``-strand fragments are
    reverse-complemented with an RNA alphabet translation (``tr/AUGC/UACG/``).
    """
    with open(out_filename, "w") as fa:
        for key in keys:
            frag = clus_hits[key]["frag"]
            part = clus_hits[key]["part"]
            start = frag.start - 1
            length = frag.stop - frag.start + 1
            seqid = frag.seqid
            if frag.strand == "+":
                seq = seq_map[seqid][start : start + length]
            elif frag.strand == "-":
                seq = seq_map[seqid][start : start + length]
                seq = seq.translate(str.maketrans("AUGC", "UACG"))[::-1]
            else:
                raise ValueError(f"Strand Error for frag {key}! Exit...")
            loc = _get_true_location(locations.get(seqid), seq_map[seqid], frag)
            fr = key.replace("#", "_")
            fa.write(
                f">{fr} RESULT {part[5]} SCORE {part[1]} EVALUE {part[2]}"
                f" CLUSTER {part[4]} LOC {loc} "
            )
            fa.write(hdr_map[seqid] + "\n")
            fa.write(seq + "\n")


def _type_hits(
    clus_hits: dict[str, dict],
    fasta_dir: Path,
    model_ids: set[str],
    merge_overlap: float,
) -> None:
    """Port of ``getHitMap`` — annotate cluster hits with TYPE=MODEL when they
    overlap a fragment of a model-tree sequence (data.map fragments whose
    VALUE is a first-token id in any model_tree_fa file).

    The BLASTCLUST typing from ``FASTA/intermediate.blast_clusters.N`` files
    is omitted (never produced by the GraphClust-2 workflow — see module
    docstring).
    """
    hit_frags = sorted(
        (h["frag"] for h in clus_hits.values()), key=lambda f: f.seqid
    )
    all_frags = read_fragments(fasta_dir / "data.map")
    model_frags = sorted(
        (f for f in all_frags if str(f.value) in model_ids),
        key=lambda f: f.seqid,
    )
    if not model_frags:
        return
    model_ols = fragment_overlap(model_frags, hit_frags, merge_overlap, False)
    for ol in model_ols:
        clus_hits[hit_frags[ol[1]].key]["type"] = "MODEL"


def _read_fasta_maps(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    """``read_fasta_file`` without make_unique (as gc_res.pl calls it):
    returns (id -> seq, id -> header) maps keyed by the first header token."""
    seq_map: dict[str, str] = {}
    hdr_map: dict[str, str] = {}
    for rec in read_fasta_file(path, make_unique=False):
        seq_map[rec.id] = rec.seq
        hdr_map[rec.id] = rec.header
    return seq_map, hdr_map


def _collect_results(
    part_file: Path,
    results_dir: Path,
    fasta_dir: Path,
    model_tree_files: Sequence[Path],
    params: CollectParams,
) -> tuple[dict[str, Path], dict[str, Path], dict[str, Path], int]:
    """Port of ``collect_results`` + the whole of ``gc_res.pl``.

    Writes ``<idx>.cluster.{part,all,all.fa,top<N>.fa,stats}`` per cluster
    plus the concatenated, column-aligned ``cluster.final.stats``.  Returns
    (cluster_all, cluster_all_fa, cluster_top_fa, n_clusters).
    """
    part = read_partition(part_file)
    # perl: sort { $a <=> $b } unique( map { $_->[5] } @{$part} )
    res_clus_sort = sorted({row[5] for row in part}, key=_num_key)
    if not res_clus_sort:
        return {}, {}, {}, 0

    seq_map, hdr_map = _read_fasta_maps(fasta_dir / "data.fasta.scan")
    locations: dict[str, str] = {}
    with open(fasta_dir / "data.locations") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            ent = line.split()
            locations[ent[0]] = ent[1]

    # model ids: union of first-header-token ids over ALL model tree files
    # (perl re-reads them per cluster; hoisted — the union is identical)
    model_ids: set[str] = set()
    for f in sorted(model_tree_files, key=lambda p: p.name):
        for rec in read_fasta_file(f, make_unique=False):
            model_ids.add(rec.id)

    cluster_all: dict[str, Path] = {}
    cluster_all_fa: dict[str, Path] = {}
    cluster_top_fa: dict[str, Path] = {}
    stats_lines: list[str] = []

    for clus_idx in res_clus_sort:
        rows = [row for row in part if row[5] == clus_idx]
        clus_hits: dict[str, dict] = {}
        for p in rows:
            key = p[0]
            clus_hits[key] = {
                "type": "CMSEARCH",
                "part": p,
                "key": key,
                "frag": str2frag(key),
            }
        _type_hits(clus_hits, fasta_dir, model_ids, params.merge_overlap)

        # ---- <idx>.cluster.part (perl: hash key order -> partition order)
        clus_dir = results_dir / clus_idx
        part_out = Path(f"{clus_dir}.cluster.part")
        part_out.write_text(
            "".join(" ".join(clus_hits[p[0]]["part"]) + "\n" for p in rows)
        )
        make_col(part_out)

        # ---- <idx>.cluster.all: MODEL hits first, then the rest, each by
        # bitscore desc (perl: hash order + stable sort -> partition order)
        def _by_score_desc(keys: Sequence[str]) -> list[str]:
            return sorted(keys, key=lambda k: -_pnum(clus_hits[k]["part"][1]))

        all_keys = list(clus_hits)
        model_keys = _by_score_desc(
            [k for k in all_keys if clus_hits[k]["type"] == "MODEL"]
        )
        other_keys = _by_score_desc(
            [k for k in all_keys if clus_hits[k]["type"] != "MODEL"]
        )
        all_out = Path(f"{clus_dir}.cluster.all")
        lines: list[str] = []
        for k in model_keys:
            h = clus_hits[k]
            score, clus = h["part"][1], h["part"][4]
            lines.append(
                f"{k} RESULT  {clus_idx}  CM_SCORE {score} MODEL {clus} "
                f"{hdr_map[h['frag'].seqid]}"
            )
        for k in other_keys:
            h = clus_hits[k]
            score, clus = h["part"][1], h["part"][4]
            lines.append(
                f"{k} RESULT {clus_idx}   CM_SCORE {score} "
                f"{h['type']} {clus} {hdr_map[h['frag'].seqid]}"
            )
        all_out.write_text("".join(line + "\n" for line in lines))
        make_col(all_out)
        cluster_all[clus_idx] = all_out

        # ---- <idx>.cluster.top<N>.fa (old alignTopResults R2R pipeline is
        # replaced by the Phase-6 R2R stage; only the FASTA is written)
        top_hits = [
            k for k in _by_score_desc(all_keys)
            if _pnum(clus_hits[k]["part"][1]) > 0
        ][: params.results_top_num]
        top_out = Path(f"{clus_dir}.cluster.top{params.results_top_num}.fa")
        _write_cluster_fasta(
            top_hits, clus_hits, seq_map, hdr_map, locations, top_out
        )
        cluster_top_fa[clus_idx] = top_out

        # ---- <idx>.cluster.all.fa (perl: hash order -> partition order)
        all_fa_out = Path(f"{clus_dir}.cluster.all.fa")
        _write_cluster_fasta(
            all_keys, clus_hits, seq_map, hdr_map, locations, all_fa_out
        )
        cluster_all_fa[clus_idx] = all_fa_out

        # ---- <idx>.cluster.stats
        orig_seqs: list[str] = []
        for k in _by_score_desc(all_keys):
            if _pnum(clus_hits[k]["part"][1]) > 0:
                m = _ORIGID_RE.search(hdr_map[clus_hits[k]["frag"].seqid])
                if m:
                    orig_seqs.append(m.group(1))
        # perl unique() is hash order; count is order-independent — use
        # order-preserving first-occurrence for determinism
        ids_unique = list(dict.fromkeys(orig_seqs))
        # MODELS count: unique original (candidate) cluster names
        n_orig_clus = len({p[4] for p in rows})
        stats_out = Path(f"{clus_dir}.cluster.stats")
        stats_out.write_text(
            f"CLUSTER {clus_idx} SEQS {len(clus_hits)} "
            f"IDS_UNIQUE {len(ids_unique)} MODELS {n_orig_clus} \n"
        )
        stats_lines.append(stats_out.read_text())

    final_stats = results_dir / "cluster.final.stats"
    final_stats.write_text("".join(stats_lines))
    make_col(final_stats)
    return cluster_all, cluster_all_fa, cluster_top_fa, len(res_clus_sort)


# ---------------------------------------------------------------------------
# port of evaluation.py — fullTab.tabular, evaluation.txt, RESULTS.zip
# ---------------------------------------------------------------------------


def _run_evaluation(fasta_dir: Path, results_dir: Path) -> tuple[Path, Path]:
    """Port of ``evaluation.py``.

    * ``fullTab.tabular``: one ``header<TAB>cluster`` line per input
      sequence — cluster hits first (from ``RESULTS/*.cluster.all``), then
      every sequence whose ORIGID did not appear in any cluster, each in its
      own singleton cluster (numbering continues after the found clusters).
    * ``evaluation.txt``: sklearn completeness/homogeneity/ARI/AMI/v-measure
      over (ORIGHEAD family, cluster label); ``NA`` when <=1 header.
    * ``RESULTS.zip``: zip of the RESULTS dir (arcnames relative to it).
    """
    from sklearn import metrics

    data_names = fasta_dir / "data.names"
    list_of_clusters: list[str] = []
    list_of_headers: list[str] = []
    ids_names: set[str] = set()

    with open(data_names) as fh:
        for line in fh:
            splits = line.split()
            if len(splits) >= 6:
                ids_names.add(splits[3])

    black_list: list[str] = []
    number_of_clusters = 0
    cluster_all_files = sorted(
        p.name for p in results_dir.glob("*.cluster.all")
    )
    for name in cluster_all_files:
        number_of_clusters += 1
        with open(results_dir / name) as fh:
            for line in fh:
                splits = line.split()
                header, idd = "", ""
                if len(splits) >= 11:
                    header = splits[10]
                    idd = splits[8]
                clust_num = splits[2] if len(splits) >= 3 else ""
                list_of_headers.append(header)
                list_of_clusters.append(clust_num)
                if idd in ids_names:
                    black_list.append(idd)

    # one cluster per unassigned sequence, numbering continues
    number_of_clusters += 1
    with open(data_names) as fh:
        for line in fh:
            splits = line.split()
            full_header, full_id = "", ""
            if len(splits) >= 6:
                full_header = splits[5]
                full_id = splits[3]
            if full_id not in black_list or len(full_header) == 0:
                list_of_headers.append(full_header)
                list_of_clusters.append(str(number_of_clusters))
                number_of_clusters += 1

    full_tab = results_dir / "fullTab.tabular"
    full_tab.write_text(
        "".join(
            f"{list_of_headers[i]}\t{list_of_clusters[i]}\n"
            for i in range(len(list_of_clusters))
        )
    )

    evaluation = results_dir / "evaluation.txt"
    if len(list_of_headers) > 1:
        scores = [
            ("completeness_score", metrics.completeness_score(
                list_of_headers, list_of_clusters)),
            ("homogeneity_score", metrics.homogeneity_score(
                list_of_headers, list_of_clusters)),
            ("adjusted_rand_score", metrics.adjusted_rand_score(
                list_of_headers, list_of_clusters)),
            ("adjusted_mutual_info_score", metrics.adjusted_mutual_info_score(
                list_of_headers, list_of_clusters)),
            ("v_measure_score", metrics.v_measure_score(
                list_of_headers, list_of_clusters)),
        ]
        evaluation.write_text(
            "".join(f"{name} : {value}\n" for name, value in scores)
        )
    else:
        evaluation.write_text(
            "completeness_score : NA \nhomogeneity_score : NA \n"
            "adjusted_rand_score : NA \nadjusted_mutual_info_score : NA \n"
            "v_measure_score : NA"
        )

    # port of make_archive("RESULTS", "zip", root_dir=results_dir): walk
    # RESULTS/ ourselves so arcnames are relative to it (the golden zip also
    # contains directory entries and a "./" root entry)
    results_zip = results_dir.parent / "RESULTS.zip"
    if results_zip.exists():
        results_zip.unlink()
    with zipfile.ZipFile(results_zip, "w") as zf:
        for path in sorted(results_dir.rglob("*")):
            arc = path.relative_to(results_dir).as_posix()
            if path.is_dir():
                zf.writestr(arc + "/", "")
            else:
                zf.write(path, arc)
    return full_tab, evaluation


# ---------------------------------------------------------------------------
# main entry point — port of the glob_res.pl main flow
# ---------------------------------------------------------------------------


def run_collection(
    fasta_dir: str | Path,
    cmsearch_tblouts: Sequence[tuple[int, int, str | Path]],
    model_tree_fa: Sequence[tuple[int, int, str | Path]] = (),
    params: CollectParams | None = None,
    *,
    ci: int = 1,
    prev_final_soft: str | Path | None = None,
    prev_used_cmsearch: str | Path | None = None,
    prev_combined_cm: str | Path | None = None,
    outdir: str | Path,
    force: bool = False,
) -> CollectResult:
    """Port of the ``glob_res.pl`` main flow (+ inline ``gc_res.pl`` and
    ``evaluation.py``).

    Parameters
    ----------
    fasta_dir:
        The preprocessing ``FASTA/`` directory (``data.names``, ``data.map``,
        ``data.fasta.scan``, ``data.locations``).
    cmsearch_tblouts:
        ``(round, index, tblout-path)`` per candidate cluster — the cmsearch
        tblout datasets wired into the Galaxy tool's ``cmsearch_results``.
    model_tree_fa:
        ``(round, index, path)`` per candidate cluster's model-tree FASTA
        (the ``CLUSTER/<CI>.<i>.model.tree.fa`` files).
    ci:
        Iteration count (perl ``$CI``).  Only the last round's body runs
        (``next if round < round_max && round_last``).
    prev_final_soft / prev_used_cmsearch / prev_combined_cm:
        Round-2 wiring: the previous round's ``final_partition.soft``,
        ``final_partition.used_cmsearch`` and ``combined_cm_out``.  Hits of
        already-used clusters are reused verbatim from the soft partition
        (``part2frags``) instead of being re-parsed from new tblouts.
    """
    params = params or CollectParams()
    fasta_dir = Path(fasta_dir)
    outdir = ensure_dir(Path(outdir))

    def _result(n_clusters: int = 0, n_hits: int = 0) -> CollectResult:
        results_dir = outdir / "RESULTS"
        return CollectResult(
            outdir=outdir,
            results_dir=results_dir,
            final_stats=results_dir / "cluster.final.stats",
            full_tab=results_dir / "fullTab.tabular",
            final_soft=results_dir / "partitions" / "final_partition.soft",
            final_hard_best=results_dir / "partitions"
            / "final_partition.hard.best",
            final_hard_merged=results_dir / "partitions"
            / "final_partition.hard.merged",
            final_used_cmsearch=results_dir / "partitions"
            / "final_partition.used_cmsearch",
            final_overlap_matrix=results_dir / "partitions"
            / "final_overlap.matrix",
            final_overlap_map=results_dir / "partitions"
            / "final_overlap.map",
            combined_cm_out=outdir / "combined_cm_out",
            evaluation=results_dir / "evaluation.txt",
            results_zip=outdir / "RESULTS.zip",
            n_clusters=n_clusters,
            n_partition_hits=n_hits,
        )

    marker = outdir / _DONE_MARKER
    if marker.exists() and not force:
        log.info(
            "collect stage already complete in %s — skipping (use force=True "
            "to redo)", outdir)
        res = _result()
        if res.final_stats.exists():
            res.n_clusters = sum(
                1 for line in res.final_stats.read_text().splitlines()
                if line.strip())
            res.n_partition_hits = sum(
                1 for line in res.final_hard_merged.read_text().splitlines()
                if line.strip())
        return res

    # ---- combined_cm_out: accumulate `##.R.I` marker + tblout content,
    # per-candidate files in string-sorted "R.I" order (perl globs and sorts
    # CMSEARCH/* filenames).  Round >=2 starts from the previous round's
    # combined_cm_out (perl `cp $combined_cm combined_cm_out`).
    combined = outdir / "combined_cm_out"
    if prev_combined_cm is not None:
        shutil.copyfile(prev_combined_cm, combined)
    else:
        combined.write_bytes(b"")
    for _round, _index, tblout in sorted(
        cmsearch_tblouts, key=lambda t: f"{t[0]}.{t[1]}"
    ):
        with open(combined, "ab") as fh:
            fh.write(f"##.{_round}.{_index}\n".encode())
            with open(tblout, "rb") as src:
                shutil.copyfileobj(src, fh)

    # ---- split combined_cm_out at the `##.R.I` markers (in memory; the
    # perl split_dir round-trip only re-sorts by round/index).  Lines before
    # the first marker would go to a dot-file that the perl glob never picks
    # up, so they are dropped here.
    marker_re = re.compile(r"(##.)(\d+\.)(\d+)")
    blocks: dict[str, list[str]] = {}
    name: str | None = None
    text = combined.read_text()
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    for line in lines:
        m = marker_re.search(line)
        if m:
            name = f"{m.group(2)[:-1]}.{m.group(3)}"
            blocks.setdefault(name, [])
            continue
        if name is not None:
            blocks[name].append(line)

    # ---- reuse bookkeeping from the previous round (perl $exist_part /
    # $exist_part_used)
    exist_part: list[list[str]] | None = None
    exist_part_used: set[str] = set()
    if prev_final_soft is not None and prev_used_cmsearch is not None:
        exist_part = read_partition(prev_final_soft)
        for row in read_partition(prev_used_cmsearch):
            exist_part_used.add(row[0])

    # ---- parse/filter hits per candidate cluster (perl: sorted split_dir
    # files; processing order does not affect the output, keys are sorted
    # numerically in the round loop)
    round_last = ci
    round_max = 0
    hitlists: dict[str, list[CMHit]] = {}
    clus_meta: dict[str, tuple[int, int]] = {}
    scores_dir = outdir / "split_dir"
    for key in sorted(blocks):
        _round, _index = (int(x) for x in key.split("."))
        if round_last and _round > round_last:
            continue
        round_max = max(round_max, _round)
        if key not in exist_part_used:
            hits = _read_cm_tabfile(
                blocks[key], key, params,
                scores_dir / f"{key}.tab.scores",
            )
            exist_part_used.add(key)
        else:
            hits = _part2frags([r for r in (exist_part or []) if r[4] == key])
        # clusters with fewer than 2 filtered hits are skipped (but still
        # count as "used")
        if len(hits) < 2:
            continue
        hitlists[key] = hits
        clus_meta[key] = (_round, _index)

    eval_dir = ensure_dir(outdir / "EVAL" / "partitions")
    ol_dir = ensure_dir(outdir / "EVAL" / "overlap")
    results_dir = ensure_dir(outdir / "RESULTS" / "partitions")

    if round_last:
        round_max = round_last
    if round_max == 0:
        # no clusters at all — perl `exit`s after touching an empty
        # final_partition.hard.merged
        (results_dir / "final_partition.hard.merged").write_text("")
        marker.touch()
        return _result()

    for _round in range(1, round_max + 1):
        if _round < round_max and round_last:
            continue
        keys = [k for k in hitlists if clus_meta[k][0] <= _round]
        keys.sort(key=lambda k: (clus_meta[k][0], clus_meta[k][1], k))

        # identity merge map: each cluster maps to itself
        old2new_orig = {k: k for k in keys}
        all_hits = [h for k in keys for h in hitlists[k]]
        all_hits.sort(key=lambda h: h.seqid)  # stable

        # soft partition
        soft_map = _filter_clusters(all_hits, old2new_orig,
                                    params.min_cluster_size)
        clus2idx = _get_clus2idx(clus_meta, soft_map)
        _write_partition(all_hits, clus2idx, soft_map,
                         eval_dir / f"{_round}.soft")

        # hard.best partition: drop redundant hits first
        hits = _make_unique_hits(all_hits, params.merge_overlap)
        hits.sort(key=lambda h: h.seqid)
        best_map = _filter_clusters(hits, old2new_orig,
                                    params.min_cluster_size)
        clus2idx = _get_clus2idx(clus_meta, best_map)
        _write_partition(hits, clus2idx, best_map,
                         eval_dir / f"{_round}.hard.best")

        # hard.merged partition: overlap matrix on the SOFT hits, then merge
        # redundant clusters and re-filter the hard hits
        merged_map = _do_overlap_matrix(
            hitlists, soft_map, ol_dir / f"{_round}.cm_overlap",
            dict(old2new_orig), params.merge_overlap, params.merge_cluster_ol,
        )
        merged_map = _filter_clusters(hits, merged_map,
                                      params.min_cluster_size)
        clus2idx = _get_clus2idx(clus_meta, merged_map)
        _write_partition(hits, clus2idx, merged_map,
                         eval_dir / f"{_round}.hard.merged")

    # ---- final data (perl: cp EVAL -> RESULTS/partitions)
    shutil.copyfile(eval_dir / f"{round_max}.soft",
                    results_dir / "final_partition.soft")
    # perl writes keys %exist_part_used in hash order; sorted is deterministic
    (results_dir / "final_partition.used_cmsearch").write_text(
        "".join(k + "\n" for k in sorted(exist_part_used))
    )
    shutil.copyfile(eval_dir / f"{round_max}.hard.merged",
                    results_dir / "final_partition.hard.merged")
    shutil.copyfile(eval_dir / f"{round_max}.hard.best",
                    results_dir / "final_partition.hard.best")
    shutil.copyfile(ol_dir / f"{round_max}.cm_overlap",
                    results_dir / "final_overlap.matrix")
    shutil.copyfile(Path(str(ol_dir / f"{round_max}.cm_overlap")
                          + ".merge_map"),
                    results_dir / "final_overlap.map")

    # ---- collect_results (part_type 0 -> hard.merged, else soft)
    part_file = (
        results_dir / "final_partition.hard.merged"
        if params.partition_type == 0
        else results_dir / "final_partition.soft"
    )
    cluster_all, cluster_all_fa, cluster_top_fa, n_clusters = _collect_results(
        part_file, outdir / "RESULTS", fasta_dir,
        [Path(p) for _r, _i, p in sorted(
            model_tree_fa, key=lambda t: f"{t[0]}.{t[1]}")],
        params,
    )
    res = _result(n_clusters)
    res.cluster_all = cluster_all
    res.cluster_all_fa = cluster_all_fa
    res.cluster_top_fa = cluster_top_fa
    if res.final_hard_merged.exists():
        res.n_partition_hits = sum(
            1 for line in res.final_hard_merged.read_text().splitlines()
            if line.strip())

    # ---- evaluation + RESULTS.zip
    full_tab, evaluation = _run_evaluation(fasta_dir, outdir / "RESULTS")
    res.full_tab = full_tab
    res.evaluation = evaluation

    marker.touch()
    log.info(
        "collection done: %d clusters, %d partition hits -> %s",
        n_clusters, res.n_partition_hits, outdir / "RESULTS")
    return res