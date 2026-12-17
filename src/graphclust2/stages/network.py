"""RNA–cluster relatedness network — Cytoscape-importable export.

This is the **new** final stage on top of the GraphClust-2 recreation: after
the collection stage has written its ``final_partition.hard.merged``, this
stage turns the partition into a bipartite RNA/cluster relatedness network
and exports it for visualisation — as GraphML for GraphML-aware tools
(Gephi, yEd, networkx) and as flat CSV tables for Cytoscape, whose current
importers read only .csv/.txt/.tsv/.cx2/.sif (not GraphML).

Graph contents
--------------

* **RNA nodes** — one per clustered *fragment* (the unit the pipeline
  actually clusters), carrying the source-sequence attributes from the
  preprocessing fragment table (``orig_id``, ``orig_header``, ``start``,
  ``end``, ``strand``, ``seq_len``) so the graph can group/label fragments
  by their original sequence.  Partition rows are keyed with the cmsearch
  *hit* coordinates (``SEQ<idx>#<hit_start>#<hit_end>#<strand>``), while
  the fragment table is keyed with the *window* coordinates; rows are
  resolved to their fragment by ``SEQ<idx>`` prefix + greatest coordinate
  overlap (one source sequence can have several overlapping windows).
  Fragments the soft partition shows to be *hybrids* (hit by candidate CMs
  of more than one final cluster) additionally carry ``hybrid`` and
  ``hybrid_clusters`` attributes.
* **Cluster nodes** — one per final cluster index, carrying ``n_members``,
  the ``source_candidate`` (the ``R.I`` contributing the most partition hits,
  ties: lowest key — the same pick :func:`graphclust2.pipeline.build_r2r_specs`
  uses for the R2R diagrams), all ``merged_candidates``, and the R2R diagram
  path when the r2r stage ran.
* **Membership edges** (RNA ↔ cluster) — from the partition rows, with
  ``bitscore`` / ``evalue`` / ``candidate`` attributes (the cmsearch evidence
  and originating candidate cluster).
* **Cluster–cluster edges** — three relatedness flavours:

  - ``candidate_link`` — for every candidate cluster whose hits landed in
    *more than one* final cluster (i.e. a candidate that was split by the
    overlap merge), an edge between each pair of those final clusters
    carrying the ``candidate`` key and
    ``weight = min(hit_count(c1), hit_count(c2))``.
  - ``hybrid_link`` — from the soft partition (``final_partition.soft``):
    for every pair of final clusters sharing at least one fragment whose
    soft hits include candidates of both, an RNA-level relatedness edge.
    ``weight`` = shared fragments, ``source_only_weight`` = the subset hit
    by both clusters' *source* CMs (the strict view).
  - ``overlap_link`` — from the collection's ``final_overlap.matrix``:
    candidate CM pairs in different final clusters whose (symmetric)
    hit-overlap fraction reaches ``overlap_min_frac`` (default 0.5) mark
    their clusters as related families.  ``weight`` = number of such
    candidate pairs, plus ``max_frac`` (best symmetric overlap seen) and
    ``source_max_frac`` (the source-CM-vs-source-CM overlap).

The graph is a :class:`networkx.MultiGraph` (a candidate can relate the same
cluster pair alongside another candidate); GraphML round-trips multi-edges.

Output layout (under ``OUTDIR/network/``):

* ``network.graphml``     — the graph (Gephi, yEd, networkx, ...);
* ``network_edges.csv``   — flat edge table (``source``, ``target``,
  ``edge_type``, ``weight``, ``candidate``, ``bitscore``, ``evalue``,
  ``source_only_weight``, ``max_frac``, ``source_max_frac`` — the union of
  all edge attributes, empty where an edge type carries none) — Cytoscape:
  File → Import → Import → Network from File;
* ``network_nodes.csv``   — node table (``id`` + every node attribute) —
  Cytoscape table import, joinable to the network on ``id``;
* ``network.stats.txt``   — node/edge counts plus a per-cluster summary;
* ``.network.done``       — resume marker (the other stages' convention;
  ``force=True`` redoes the stage).
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Sequence

from ..utils import ensure_dir, log
from .collect import CollectResult
from .nspdk import read_partition
from .preprocess import Fragment

__all__ = [
    "NetworkResult",
    "build_network",
    "run_network_stage",
]

_DONE_MARKER = ".network.done"
_GRAPHML_NAME = "network.graphml"
_EDGES_CSV_NAME = "network_edges.csv"
_NODES_CSV_NAME = "network_nodes.csv"
_STATS_NAME = "network.stats.txt"

# Flat edge-table columns (Cytoscape "Network from File"): the union of all
# edge attributes, empty where an edge type does not carry one.
_EDGE_CSV_COLUMNS = (
    "source", "target", "edge_type", "weight", "candidate", "bitscore",
    "evalue", "source_only_weight", "max_frac", "source_max_frac",
)

# XML IDs (GraphML node/edge identifiers) must be NCNames: start with a
# letter/underscore, then letters/digits/./_/-.  Fragment keys contain '#'
# and '+', so they are sanitised; the original key is kept as the
# 'fragment_key' attribute (the key alphabet [A-Za-z0-9#+-] maps injectively
# under this substitution, so no collisions can occur).
_NON_NCNAME_RE = re.compile(r"[^A-Za-z0-9_.-]")


def _num_key(key: str) -> tuple[int, ...]:
    """Numeric sort key for dotted index keys (``R.I`` or a cluster index)."""
    try:
        return tuple(int(x) for x in key.split("."))
    except ValueError:  # pragma: no cover - defensive
        return (9999,)


def _node_id_for_key(key: str) -> str:
    """XML-ID-safe GraphML node id for a fragment key."""
    safe = _NON_NCNAME_RE.sub("_", key)
    if not safe or not (safe[0].isalpha() or safe[0] == "_"):
        safe = "x_" + safe
    return f"rna_{safe}"


def _to_float(s: str) -> float | None:
    """Best-effort numeric conversion (partition scores; ``-`` = no value)."""
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def _resolve_count(counter: Counter) -> str:
    """The most frequent key, ties broken by numeric key order."""
    return sorted(counter, key=lambda k: (-counter[k], _num_key(k)))[0]


# ---------------------------------------------------------------------------
# relatedness-signal inputs (soft partition / overlap matrix / overlap map)
# ---------------------------------------------------------------------------


def _parse_overlap_cell(cell: str) -> float:
    """Overlap-matrix cell ``f(num/den)`` (or a bare ``0``) -> fraction."""
    if "(" in cell:
        cell = cell.split("(", 1)[0]
    try:
        return float(cell)
    except ValueError:  # pragma: no cover - defensive
        return 0.0


def _read_overlap_matrix(path: Path) -> dict[str, dict[str, float]]:
    """Parse the collection's ``final_overlap.matrix`` — candidate×candidate
    *directional* hit-overlap fractions (row ``i``, column ``j``: fraction of
    i's hits that overlap j's hits, as written by ``_do_overlap_matrix``).

    Returns ``{row_key: {col_key: fraction}}``; header/CLASS lines are
    consumed, unparsable rows are skipped with a warning.
    """
    mat: dict[str, dict[str, float]] = {}
    keys: list[str] = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "#":
            keys = fields[2:]  # "# MODEL k1 k2 ..."
            continue
        if fields[0] == "MODEL":
            continue  # "MODEL CLASS 0 0 ..."
        if not keys:
            log.warning("network: %s has no '# MODEL' header — skipping", path)
            return {}
        if len(fields) != 2 + len(keys):
            log.warning(
                "network: %s row %s has %d fields (expected %d) — skipping",
                path, fields[0], len(fields), 2 + len(keys),
            )
            continue
        mat[fields[0]] = dict(zip(
            keys, (_parse_overlap_cell(c) for c in fields[2:])
        ))
    return mat


def _candidate_cluster_map(
    cand_clus: dict[str, Counter],
    rep_clus: dict[str, Counter],
    overlap_map: Path,
) -> dict[str, str]:
    """Candidate ``R.I`` -> final cluster index.

    Primary source: the hard.merged rows (the candidate that produced each
    surviving hit, and the cluster it landed in).  Extended by the overlap
    map (merge groups) so candidates whose hits were all pruned still map to
    their cluster; hit-based assignments win on conflict (with a warning).
    """
    cand2clus: dict[str, str] = {}
    for cand, per_clus in cand_clus.items():
        if len(per_clus) > 1:
            log.warning(
                "network: candidate %s hits land in multiple final clusters "
                "(%s) — using the most frequent", cand, dict(per_clus),
            )
        cand2clus[cand] = _resolve_count(per_clus)
    for rep, per_clus in rep_clus.items():
        if len(per_clus) > 1:
            log.warning(
                "network: cluster representative %s maps to multiple final "
                "clusters (%s) — using the most frequent", rep, dict(per_clus),
            )
    rep2clus = {rep: _resolve_count(c) for rep, c in rep_clus.items()}

    if not overlap_map.exists():
        log.info(
            "network: %s does not exist — candidates without surviving "
            "hits stay unmapped", overlap_map,
        )
        return cand2clus
    for line in overlap_map.read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        clus = rep2clus.get(fields[0])
        if clus is None:
            log.warning(
                "network: overlap-map group %s has no known final cluster "
                "(filtered out?) — skipping the group", fields[0],
            )
            continue
        for cand in fields:
            known = cand2clus.get(cand)
            if known is None:
                cand2clus[cand] = clus
            elif known != clus:
                log.warning(
                    "network: candidate %s is in the overlap-map group of "
                    "cluster %s but its hits landed in cluster %s — keeping "
                    "the hit-based mapping", cand, clus, known,
                )
    return cand2clus


def _marker_counts(marker: Path) -> dict[str, str]:
    """Parse the resume marker's ``key=value`` pairs (empty if unreadable)."""
    try:
        text = marker.read_text()
    except OSError:  # pragma: no cover - defensive
        return {}
    out: dict[str, str] = {}
    for part in text.split():
        key, sep, value = part.partition("=")
        if sep:
            out[key] = value
    return out


# ---------------------------------------------------------------------------
# Cytoscape-friendly flat-table exports
# ---------------------------------------------------------------------------


def _write_edge_csv(graph: object, path: Path) -> None:
    """Flat edge table (Cytoscape: File → Import → Import → Network from
    File): one row per (multi-)edge, columns per :data:`_EDGE_CSV_COLUMNS`
    (empty where an edge type carries no value)."""
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(_EDGE_CSV_COLUMNS)
        for u, v, attrs in graph.edges(data=True):
            writer.writerow(
                [u, v] + [attrs.get(col, "") for col in _EDGE_CSV_COLUMNS[2:]]
            )


def _write_node_csv(graph: object, path: Path) -> None:
    """Node table (``id`` + every node attribute) — import as a Cytoscape
    table and join to the network on ``id``."""
    attr_keys: set[str] = set()
    for _, attrs in graph.nodes(data=True):
        attr_keys.update(attrs)
    fixed = ["node_type", "label"]
    columns = ["id"] + fixed + sorted(attr_keys - set(fixed))
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(columns)
        for node, attrs in graph.nodes(data=True):
            writer.writerow(
                [node] + [attrs.get(col, "") for col in columns[1:]]
            )


def _resolve_fragment(
    key: str,
    exact: dict[str, Fragment],
    by_prefix: dict[str, list[Fragment]],
) -> Fragment | None:
    """Find the preprocessing fragment a partition row refers to.

    Partition rows are keyed with the *cmsearch hit* coordinates
    (``SEQ<idx>#<hit_start>#<hit_end>#<strand>`` — the reference collect
    logic builds them from the tblout START/STOP fields), while the fragment
    table is keyed with the *window* coordinates.  The ``SEQ<idx>`` prefix
    is shared by all windows of one source sequence, so resolve by prefix
    and pick the window with the greatest coordinate overlap with the hit
    span (ties: lowest start — deterministic).
    """
    frag = exact.get(key)
    if frag is not None:
        return frag
    parts = key.split("#")
    if len(parts) < 3:
        return None
    cands = by_prefix.get(parts[0])
    if not cands:
        return None
    if len(cands) == 1:
        return cands[0]
    try:
        h_start, h_end = int(parts[1]), int(parts[2])
    except ValueError:
        return cands[0]

    def _overlap(f: Fragment) -> int:
        return max(0, min(f.end, h_end) - max(f.start, h_start) + 1)

    return min(cands, key=lambda f: (-_overlap(f), f.start))


# ---------------------------------------------------------------------------
# results
# ---------------------------------------------------------------------------


@dataclass
class NetworkResult:
    """Outcome of :func:`run_network_stage`."""

    outdir: Path
    graphml: Path
    stats: Path
    edges_csv: Path | None = None
    nodes_csv: Path | None = None
    n_rna_nodes: int = 0
    n_cluster_nodes: int = 0
    n_membership_edges: int = 0
    n_cluster_link_edges: int = 0
    n_hybrid_link_edges: int = 0
    n_overlap_link_edges: int = 0
    n_hybrid_fragments: int = 0

    @property
    def n_edges(self) -> int:
        return (
            self.n_membership_edges
            + self.n_cluster_link_edges
            + self.n_hybrid_link_edges
            + self.n_overlap_link_edges
        )


# ---------------------------------------------------------------------------
# graph construction
# ---------------------------------------------------------------------------


def build_network(
    collection: CollectResult,
    fragments: Sequence[Fragment],
    *,
    r2r_diagrams: dict[str, Path] | None = None,
    overlap_min_frac: float = 0.5,
) -> tuple[object, dict, dict[str, dict]]:
    """Build the RNA–cluster relatedness graph from the collection's final
    partition.

    ``r2r_diagrams`` maps final-cluster index (``"1"``, ``"2"``, ...) to the
    r2r stage's SVG path for that cluster (added as the ``r2r_svg`` node
    attribute when present).  ``overlap_min_frac`` is the candidate-pair
    overlap fraction at which two final clusters become an ``overlap_link``
    (default 0.5).

    The soft partition and the overlap matrix are optional: a missing file
    warns and skips that signal (the graph still carries the membership and
    split-candidate edges).

    Returns ``(graph, counts, cluster_summaries)`` where ``graph`` is a
    :class:`networkx.MultiGraph`, ``counts`` a dict with the node/edge
    counters (``rna_nodes``, ``cluster_nodes``, ``membership_edges``,
    ``cluster_link_edges``, ``hybrid_link_edges``, ``overlap_link_edges``,
    ``hybrid_fragments``, ``hybrid_flagged_nodes``), and ``cluster_summaries``
    maps each cluster index to ``{"members": int, "source_candidate": str,
    "merged_candidates": str}``.
    """
    import networkx as nx

    frag_by_key = {f.key: f for f in fragments}
    by_prefix: dict[str, list[Fragment]] = {}
    for f in fragments:
        by_prefix.setdefault(f.key.split("#", 1)[0], []).append(f)
    r2r_diagrams = r2r_diagrams or {}

    rows: list[list[str]] = []
    part_file = collection.final_hard_merged
    if part_file.exists():
        rows = [row for row in read_partition(part_file) if len(row) >= 6]
    else:
        log.warning("network: %s does not exist — empty graph", part_file)

    graph = nx.MultiGraph()
    counts = {
        "rna_nodes": 0,
        "cluster_nodes": 0,
        "membership_edges": 0,
        "cluster_link_edges": 0,
        "hybrid_link_edges": 0,
        "overlap_link_edges": 0,
        "hybrid_fragments": 0,
        "hybrid_flagged_nodes": 0,
    }

    # ---- RNA (fragment) nodes + membership edges ---------------------------
    # candidate -> final cluster -> number of hits from that candidate
    cand_hits: dict[str, dict[str, int]] = {}
    cluster_cands: dict[str, Counter] = {}
    cluster_members: Counter = Counter()
    # relatedness-signal maps: hit-origin candidate / cluster representative
    # -> the final clusters they landed in (hard.merged columns 5 and 4)
    cand_clus: dict[str, Counter] = {}
    rep_clus: dict[str, Counter] = {}

    for row in rows:
        key, bitscore, evalue, cand, clus = row[0], row[1], row[2], row[3], row[5]
        if not clus:
            continue

        node = _node_id_for_key(key)
        if not graph.has_node(node):
            attrs: dict = {"node_type": "rna", "fragment_key": key}
            frag = _resolve_fragment(key, frag_by_key, by_prefix)
            if frag is not None:
                parts = key.split("#")
                attrs.update(
                    {
                        "label": key,
                        "orig_id": frag.seq_id,
                        "orig_header": frag.header,
                        "start": frag.start,
                        "end": frag.end,
                        "strand": parts[3] if len(parts) >= 4 else "",
                        "seq_len": frag.length,
                    }
                )
            else:
                log.warning(
                    "network: fragment key %s not in the preprocessing "
                    "fragment table — emitting a minimal node", key)
            graph.add_node(node, **attrs)
            counts["rna_nodes"] += 1

        cname = f"cluster_{clus}"
        if not graph.has_node(cname):
            graph.add_node(
                cname,
                node_type="cluster",
                label=f"cluster {clus}",
                cluster_index=clus,
            )
            counts["cluster_nodes"] += 1

        edge_attrs: dict = {
            "edge_type": "membership",
            "candidate": cand,
        }
        bits = _to_float(bitscore)
        if bits is not None:
            edge_attrs["bitscore"] = bits
        ev = _to_float(evalue)
        if ev is not None:
            edge_attrs["evalue"] = ev
        graph.add_edge(node, cname, **edge_attrs)
        counts["membership_edges"] += 1

        cluster_members[clus] += 1
        origin = row[4]
        if origin:
            cand_clus.setdefault(origin, Counter())[clus] += 1
        if cand:
            rep_clus.setdefault(cand, Counter())[clus] += 1
            cluster_cands.setdefault(clus, Counter())[cand] += 1
            per_clus = cand_hits.setdefault(cand, {})
            per_clus[clus] = per_clus.get(clus, 0) + 1

    # ---- cluster node attributes -------------------------------------------
    cluster_summaries: dict[str, dict] = {}
    for clus in sorted(set(cluster_members), key=_num_key):
        cname = f"cluster_{clus}"
        counter = cluster_cands.get(clus, Counter())
        if counter:
            source = sorted(counter, key=lambda k: (-counter[k], _num_key(k)))[0]
            merged = ";".join(sorted(counter, key=_num_key))
        else:
            source, merged = "", ""
        graph.nodes[cname]["n_members"] = cluster_members[clus]
        graph.nodes[cname]["source_candidate"] = source
        graph.nodes[cname]["merged_candidates"] = merged
        svg = r2r_diagrams.get(clus)
        if svg is not None:
            graph.nodes[cname]["r2r_svg"] = str(svg)
        cluster_summaries[clus] = {
            "members": cluster_members[clus],
            "source_candidate": source,
            "merged_candidates": merged,
        }

    # ---- cluster–cluster edges (split candidates) --------------------------
    for cand in sorted(cand_hits, key=_num_key):
        per_clus = cand_hits[cand]
        cluses = sorted(per_clus, key=_num_key)
        if len(cluses) < 2:
            continue
        for a_i in range(len(cluses)):
            for b_i in range(a_i + 1, len(cluses)):
                ca, cb = cluses[a_i], cluses[b_i]
                graph.add_edge(
                    f"cluster_{ca}", f"cluster_{cb}",
                    edge_type="candidate_link",
                    candidate=cand,
                    weight=min(per_clus[ca], per_clus[cb]),
                )
                counts["cluster_link_edges"] += 1

    # ---- relatedness signals: hybrid fragments + candidate overlap ---------
    have_soft = collection.final_soft.exists()
    have_matrix = collection.final_overlap_matrix.exists()
    cand2clus: dict[str, str] = {}
    if have_soft or have_matrix:
        cand2clus = _candidate_cluster_map(
            cand_clus, rep_clus, collection.final_overlap_map
        )
    src_of = {
        clus: s["source_candidate"]
        for clus, s in cluster_summaries.items()
    }

    # hybrid_link: fragments whose soft hits include candidates of more
    # than one final cluster — RNA-level relatedness between them.  The
    # weights count ALL soft-partition fragments (the collection's full
    # hit table); only the ones that made it into the network also get
    # the node flags.
    if have_soft:
        frag_cands: dict[str, set[str]] = {}
        for row in read_partition(collection.final_soft):
            if len(row) >= 6:
                frag_cands.setdefault(row[0], set()).add(row[4])
        pair_frags: Counter = Counter()
        pair_source: Counter = Counter()
        for key, cands in frag_cands.items():
            cls = sorted(
                {cand2clus[c] for c in cands if c in cand2clus},
                key=_num_key,
            )
            if len(cls) < 2:
                continue
            counts["hybrid_fragments"] += 1
            node = _node_id_for_key(key)
            if graph.has_node(node):
                graph.nodes[node]["hybrid"] = True
                graph.nodes[node]["hybrid_clusters"] = ";".join(cls)
                counts["hybrid_flagged_nodes"] += 1
            for a, b in combinations(cls, 2):
                pair_frags[(a, b)] += 1
                sa, sb = src_of.get(a, ""), src_of.get(b, "")
                if sa and sa in cands and sb and sb in cands:
                    pair_source[(a, b)] += 1
        for (a, b) in sorted(
            pair_frags, key=lambda p: (_num_key(p[0]), _num_key(p[1]))
        ):
            graph.add_edge(
                f"cluster_{a}", f"cluster_{b}",
                edge_type="hybrid_link",
                weight=pair_frags[(a, b)],
                source_only_weight=pair_source.get((a, b), 0),
            )
            counts["hybrid_link_edges"] += 1
    else:
        log.warning(
            "network: %s does not exist — no hybrid_link edges",
            collection.final_soft,
        )

    # overlap_link: candidate CM pairs in different final clusters whose
    # (symmetric) hit-overlap fraction reaches overlap_min_frac — the
    # sub-cluster families the overlap merge kept apart.
    if have_matrix:
        mat = _read_overlap_matrix(collection.final_overlap_matrix)
        keys = list(mat)
        pair_qual: Counter = Counter()
        pair_max: dict[tuple[str, str], float] = {}
        for i, a in enumerate(keys):
            ca = cand2clus.get(a)
            if ca is None:
                continue
            for b in keys[i + 1:]:
                cb = cand2clus.get(b)
                if cb is None or ca == cb:
                    continue
                frac = max(mat[a].get(b, 0.0), mat[b].get(a, 0.0))
                pair = (
                    (ca, cb) if _num_key(ca) <= _num_key(cb)
                    else (cb, ca)
                )
                pair_max[pair] = max(pair_max.get(pair, 0.0), frac)
                if frac >= overlap_min_frac:
                    pair_qual[pair] += 1
        for pair in sorted(
            pair_qual, key=lambda p: (_num_key(p[0]), _num_key(p[1]))
        ):
            ca, cb = pair
            sa, sb = src_of.get(ca, ""), src_of.get(cb, "")
            src_max = 0.0
            if sa and sb and sa in mat and sb in mat:
                src_max = max(
                    mat[sa].get(sb, 0.0), mat[sb].get(sa, 0.0)
                )
            graph.add_edge(
                f"cluster_{ca}", f"cluster_{cb}",
                edge_type="overlap_link",
                weight=pair_qual[pair],
                max_frac=pair_max[pair],
                source_max_frac=src_max,
            )
            counts["overlap_link_edges"] += 1
    else:
        log.warning(
            "network: %s does not exist — no overlap_link edges",
            collection.final_overlap_matrix,
        )

    return graph, counts, cluster_summaries


# ---------------------------------------------------------------------------
# stats file
# ---------------------------------------------------------------------------


def _format_stats(
    counts: dict,
    cluster_summaries: dict[str, dict],
    r2r_diagrams: dict[str, Path] | None,
    graph: object | None = None,
) -> str:
    r2r_diagrams = r2r_diagrams or {}
    total = (
        counts["membership_edges"] + counts["cluster_link_edges"]
        + counts["hybrid_link_edges"] + counts["overlap_link_edges"]
    )
    lines = [
        "# graphclust2 relatedness network (OUTDIR/network/: graphml + "
        "edges/nodes csv + stats)",
        f"rna_nodes: {counts['rna_nodes']}",
        f"cluster_nodes: {counts['cluster_nodes']}",
        f"membership_edges: {counts['membership_edges']}",
        f"cluster_link_edges: {counts['cluster_link_edges']}",
        f"hybrid_link_edges: {counts['hybrid_link_edges']}",
        f"overlap_link_edges: {counts['overlap_link_edges']}",
        f"hybrid_fragments: {counts['hybrid_fragments']} "
        f"(flagged in the network: {counts['hybrid_flagged_nodes']})",
        f"total_edges: {total}",
        "",
    ]
    for clus in sorted(cluster_summaries, key=_num_key):
        s = cluster_summaries[clus]
        svg = r2r_diagrams.get(clus)
        lines.append(
            f"cluster {clus}: members={s['members']} "
            f"source_candidate={s['source_candidate']} "
            f"merged_candidates={s['merged_candidates'] or '-'}"
            + (f" r2r={svg}" if svg is not None else "")
        )
    if graph is not None:
        def _related(u: str, v: str) -> tuple:
            return (
                _num_key(u.removeprefix("cluster_")),
                _num_key(v.removeprefix("cluster_")),
            )

        related = sorted(
            ((u, v, d) for u, v, d in graph.edges(data=True)
             if d.get("edge_type") in ("candidate_link", "hybrid_link",
                                       "overlap_link")),
            key=lambda e: (e[2].get("edge_type", ""), _related(e[0], e[1])),
        )
        if related:
            lines.append("")
            lines.append("cluster-cluster relatedness edges:")
            for u, v, d in related:
                etype = d.get("edge_type", "")
                if etype == "hybrid_link":
                    detail = (f"weight={d.get('weight')} "
                              f"source_only_weight={d.get('source_only_weight')}")
                elif etype == "overlap_link":
                    detail = (f"weight={d.get('weight')} "
                              f"max_frac={d.get('max_frac')} "
                              f"source_max_frac={d.get('source_max_frac')}")
                else:
                    detail = (f"weight={d.get('weight')} "
                              f"candidate={d.get('candidate', '')}")
                lines.append(f"  {u} <-> {v}: {etype} {detail}")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# stage entry point
# ---------------------------------------------------------------------------


def run_network_stage(
    collection: CollectResult,
    fragments: Sequence[Fragment],
    outdir: Path | str,
    *,
    r2r_diagrams: dict[str, Path] | None = None,
    overlap_min_frac: float = 0.5,
    force: bool = False,
) -> NetworkResult:
    """Build and export the relatedness network into ``outdir`` (e.g.
    ``OUTDIR/network/``).  An existing ``.network.done`` marker short-circuits
    the stage (``force=True`` to redo); a resumed run that finds the CSV
    exports missing (pre-upgrade directory) rewrites them from the stored
    GraphML.
    """
    import networkx as nx

    outdir = ensure_dir(Path(outdir))
    marker = outdir / _DONE_MARKER
    graphml = outdir / _GRAPHML_NAME
    stats = outdir / _STATS_NAME
    edges_csv = outdir / _EDGES_CSV_NAME
    nodes_csv = outdir / _NODES_CSV_NAME

    if marker.exists() and graphml.exists() and not force:
        log.info("network diagram %s exists — skipping (use force to redo)",
                 graphml)
        graph = nx.read_graphml(graphml)  # attribute types come from the file
        n_rna = sum(1 for _, d in graph.nodes(data=True)
                    if d.get("node_type") == "rna")
        n_clus = sum(1 for _, d in graph.nodes(data=True)
                     if d.get("node_type") == "cluster")
        by_type: Counter = Counter()
        for _, _, d in graph.edges(data=True):
            by_type[d.get("edge_type", "")] += 1
        n_flagged = sum(1 for _, d in graph.nodes(data=True)
                        if d.get("hybrid") in (True, "True"))
        # the soft-partition hybrid count is not recoverable from the graph —
        # the marker carries it (older markers predate it)
        n_hybrid_frags = int(
            _marker_counts(marker).get("hybrid_fragments", n_flagged)
        )
        if not edges_csv.exists() or not nodes_csv.exists():
            log.info(
                "network: CSV exports missing — writing %s / %s from the "
                "stored graph", edges_csv.name, nodes_csv.name,
            )
            _write_edge_csv(graph, edges_csv)
            _write_node_csv(graph, nodes_csv)
        return NetworkResult(
            outdir=outdir, graphml=graphml, stats=stats,
            edges_csv=edges_csv, nodes_csv=nodes_csv,
            n_rna_nodes=n_rna, n_cluster_nodes=n_clus,
            n_membership_edges=by_type["membership"],
            n_cluster_link_edges=by_type["candidate_link"],
            n_hybrid_link_edges=by_type["hybrid_link"],
            n_overlap_link_edges=by_type["overlap_link"],
            n_hybrid_fragments=n_hybrid_frags,
        )

    graph, counts, cluster_summaries = build_network(
        collection, fragments, r2r_diagrams=r2r_diagrams,
        overlap_min_frac=overlap_min_frac,
    )
    # infer_numeric_types: weight/bitscore/evalue/start/end land in the file
    # as typed numeric attributes, so downstream tools can use them directly
    # instead of treating everything as a string
    nx.write_graphml(graph, graphml, infer_numeric_types=True)
    _write_edge_csv(graph, edges_csv)
    _write_node_csv(graph, nodes_csv)
    stats.write_text(
        _format_stats(counts, cluster_summaries, r2r_diagrams, graph)
    )
    total_edges = (
        counts["membership_edges"] + counts["cluster_link_edges"]
        + counts["hybrid_link_edges"] + counts["overlap_link_edges"]
    )
    marker.write_text(
        f"rna_nodes={counts['rna_nodes']} "
        f"cluster_nodes={counts['cluster_nodes']} "
        f"edges={total_edges} "
        f"hybrid_fragments={counts['hybrid_fragments']}\n"
    )
    log.info(
        "network: %d RNA + %d cluster nodes, %d membership + %d "
        "candidate-link + %d hybrid + %d overlap edges -> %s "
        "(+%s, %s for Cytoscape)",
        counts["rna_nodes"], counts["cluster_nodes"],
        counts["membership_edges"], counts["cluster_link_edges"],
        counts["hybrid_link_edges"], counts["overlap_link_edges"],
        graphml, edges_csv.name, nodes_csv.name,
    )
    return NetworkResult(
        outdir=outdir, graphml=graphml, stats=stats,
        edges_csv=edges_csv, nodes_csv=nodes_csv,
        n_rna_nodes=counts["rna_nodes"],
        n_cluster_nodes=counts["cluster_nodes"],
        n_membership_edges=counts["membership_edges"],
        n_cluster_link_edges=counts["cluster_link_edges"],
        n_hybrid_link_edges=counts["hybrid_link_edges"],
        n_overlap_link_edges=counts["overlap_link_edges"],
        n_hybrid_fragments=counts["hybrid_fragments"],
    )