"""RNA–cluster relatedness network — Cytoscape-importable GraphML export.

This is the **new** final stage on top of the GraphClust-2 recreation: after
the collection stage has written its ``final_partition.hard.merged``, this
stage turns the partition into a bipartite RNA/cluster relatedness network
and exports it as GraphML for visualisation in Cytoscape (or any other
GraphML/GML-aware tool).

Graph contents
--------------

* **RNA nodes** — one per clustered *fragment* (the unit the pipeline
  actually clusters), carrying the source-sequence attributes from the
  preprocessing fragment table (``orig_id``, ``orig_header``, ``start``,
  ``end``, ``strand``, ``seq_len``) so Cytoscape can group/label fragments
  by their original sequence.  Partition rows are keyed with the cmsearch
  *hit* coordinates (``SEQ<idx>#<hit_start>#<hit_end>#<strand>``), while
  the fragment table is keyed with the *window* coordinates; rows are
  resolved to their fragment by ``SEQ<idx>`` prefix + greatest coordinate
  overlap (one source sequence can have several overlapping windows).
* **Cluster nodes** — one per final cluster index, carrying ``n_members``,
  the ``source_candidate`` (the ``R.I`` contributing the most partition hits,
  ties: lowest key — the same pick :func:`graphclust2.pipeline.build_r2r_specs`
  uses for the R2R diagrams), all ``merged_candidates``, and the R2R diagram
  path when the r2r stage ran.
* **Membership edges** (RNA ↔ cluster) — from the partition rows, with
  ``bitscore`` / ``evalue`` / ``candidate`` attributes (the cmsearch evidence
  and originating candidate cluster).
* **Cluster–cluster edges** — for every candidate cluster whose hits landed
  in *more than one* final cluster (i.e. a candidate that was split by the
  overlap merge), an edge between each pair of those final clusters carrying
  the ``candidate`` key and ``weight = min(hit_count(c1), hit_count(c2))``.
  These edges are the cluster-level relatedness signal.

The graph is a :class:`networkx.MultiGraph` (a candidate can relate the same
cluster pair alongside another candidate); GraphML round-trips multi-edges,
and Cytoscape imports them natively.

Output layout (under ``OUTDIR/network/``):

* ``network.graphml``     — the graph (Cytoscape: File → Import → Network
  from File);
* ``network.stats.txt``   — node/edge counts plus a per-cluster summary;
* ``.network.done``       — resume marker (the other stages' convention;
  ``force=True`` redoes the stage).
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass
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
_STATS_NAME = "network.stats.txt"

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
    n_rna_nodes: int = 0
    n_cluster_nodes: int = 0
    n_membership_edges: int = 0
    n_cluster_link_edges: int = 0

    @property
    def n_edges(self) -> int:
        return self.n_membership_edges + self.n_cluster_link_edges


# ---------------------------------------------------------------------------
# graph construction
# ---------------------------------------------------------------------------


def build_network(
    collection: CollectResult,
    fragments: Sequence[Fragment],
    *,
    r2r_diagrams: dict[str, Path] | None = None,
) -> tuple[object, dict, dict[str, dict]]:
    """Build the RNA–cluster relatedness graph from the collection's final
    partition.

    ``r2r_diagrams`` maps final-cluster index (``"1"``, ``"2"``, ...) to the
    r2r stage's SVG path for that cluster (added as the ``r2r_svg`` node
    attribute when present).

    Returns ``(graph, counts, cluster_summaries)`` where ``graph`` is a
    :class:`networkx.MultiGraph`, ``counts`` a dict with the four
    node/edge counters, and ``cluster_summaries`` maps each cluster index to
    ``{"members": int, "source_candidate": str, "merged_candidates": str}``.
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
    }

    # ---- RNA (fragment) nodes + membership edges ---------------------------
    # candidate -> final cluster -> number of hits from that candidate
    cand_hits: dict[str, dict[str, int]] = {}
    cluster_cands: dict[str, Counter] = {}
    cluster_members: Counter = Counter()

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
        if cand:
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

    return graph, counts, cluster_summaries


# ---------------------------------------------------------------------------
# stats file
# ---------------------------------------------------------------------------


def _format_stats(
    counts: dict,
    cluster_summaries: dict[str, dict],
    r2r_diagrams: dict[str, Path] | None,
) -> str:
    r2r_diagrams = r2r_diagrams or {}
    lines = [
        "# graphclust2 relatedness network (OUTDIR/network/network.graphml)",
        f"rna_nodes: {counts['rna_nodes']}",
        f"cluster_nodes: {counts['cluster_nodes']}",
        f"membership_edges: {counts['membership_edges']}",
        f"cluster_link_edges: {counts['cluster_link_edges']}",
        f"total_edges: {counts['membership_edges'] + counts['cluster_link_edges']}",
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
    force: bool = False,
) -> NetworkResult:
    """Build and export the relatedness network into ``outdir`` (e.g.
    ``OUTDIR/network/``).  An existing ``.network.done`` marker short-circuits
    the stage (``force=True`` to redo).
    """
    import networkx as nx

    outdir = ensure_dir(Path(outdir))
    marker = outdir / _DONE_MARKER
    graphml = outdir / _GRAPHML_NAME
    stats = outdir / _STATS_NAME

    if marker.exists() and graphml.exists() and not force:
        log.info("network diagram %s exists — skipping (use force to redo)",
                 graphml)
        graph = nx.read_graphml(graphml)  # attribute types come from the file
        n_rna = sum(1 for _, d in graph.nodes(data=True)
                    if d.get("node_type") == "rna")
        n_clus = sum(1 for _, d in graph.nodes(data=True)
                     if d.get("node_type") == "cluster")
        n_mem = sum(1 for _, _, d in graph.edges(data=True)
                    if d.get("edge_type") == "membership")
        n_link = sum(1 for _, _, d in graph.edges(data=True)
                     if d.get("edge_type") == "candidate_link")
        return NetworkResult(
            outdir=outdir, graphml=graphml, stats=stats,
            n_rna_nodes=n_rna, n_cluster_nodes=n_clus,
            n_membership_edges=n_mem, n_cluster_link_edges=n_link,
        )

    graph, counts, cluster_summaries = build_network(
        collection, fragments, r2r_diagrams=r2r_diagrams
    )
    # infer_numeric_types: weight/bitscore/evalue/start/end land in the file
    # as typed numeric attributes, so Cytoscape's style mappings can use them
    # directly instead of treating everything as a string
    nx.write_graphml(graph, graphml, infer_numeric_types=True)
    stats.write_text(
        _format_stats(counts, cluster_summaries, r2r_diagrams)
    )
    marker.write_text(
        f"rna_nodes={counts['rna_nodes']} "
        f"cluster_nodes={counts['cluster_nodes']} "
        f"edges={counts['membership_edges'] + counts['cluster_link_edges']}\n"
    )
    log.info(
        "network: %d RNA + %d cluster nodes, %d membership + %d "
        "cluster-link edges -> %s",
        counts["rna_nodes"], counts["cluster_nodes"],
        counts["membership_edges"], counts["cluster_link_edges"], graphml,
    )
    return NetworkResult(
        outdir=outdir, graphml=graphml, stats=stats,
        n_rna_nodes=counts["rna_nodes"],
        n_cluster_nodes=counts["cluster_nodes"],
        n_membership_edges=counts["membership_edges"],
        n_cluster_link_edges=counts["cluster_link_edges"],
    )