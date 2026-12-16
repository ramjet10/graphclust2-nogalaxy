"""Tests for the RNA/cluster relatedness-network stage.

Unit tier only (no external binaries): graph construction from synthetic
partition files, GraphML export, resume markers.
"""

from __future__ import annotations

from pathlib import Path

import networkx as nx
import pytest

from graphclust2.stages.collect import CollectResult
from graphclust2.stages.network import (
    _node_id_for_key,
    build_network,
    run_network_stage,
)
from graphclust2.stages.preprocess import Fragment


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def _make_collect(tmp_path: Path, partition_lines: list[str]) -> CollectResult:
    """A CollectResult stand-in with a real partition file on disk."""
    outdir = tmp_path / "COLLECT"
    results_dir = outdir / "RESULTS"
    part_file = results_dir / "partitions" / "final_partition.hard.merged"
    part_file.parent.mkdir(parents=True, exist_ok=True)
    part_file.write_text("".join(line + "\n" for line in partition_lines))
    return CollectResult(
        outdir=outdir,
        results_dir=results_dir,
        final_stats=results_dir / "cluster.final.stats",
        full_tab=results_dir / "fullTab.tabular",
        final_soft=results_dir / "partitions" / "final_partition.soft",
        final_hard_best=results_dir / "partitions"
        / "final_partition.hard.best",
        final_hard_merged=part_file,
        final_used_cmsearch=results_dir / "partitions"
        / "final_partition.used_cmsearch",
        final_overlap_matrix=results_dir / "partitions" / "final_overlap.matrix",
        final_overlap_map=results_dir / "partitions" / "final_overlap.map",
        combined_cm_out=outdir / "combined_cm_out",
        evaluation=results_dir / "evaluation.txt",
        results_zip=outdir / "RESULTS.zip",
    )


def _line(key: str, bitscore: str, cand: str, clus: str,
          evalue: str = "1e-05") -> str:
    """Partition row: key bitscore evalue <cand> <cand-name> <final-idx>."""
    return f"{key} {bitscore} {evalue} {cand} {cand} {clus}"


def _frags(*keys: str) -> list[Fragment]:
    """Fragment table stand-ins for the given fragment keys."""
    frags = []
    for idx, key in enumerate(keys, start=1):
        parts = key.split("#")
        seq = "ACGU" * 5
        frags.append(
            Fragment(
                frag_id=str(idx),
                key=key,
                seq_idx=int(parts[0][3:]),
                seq_id=parts[0],
                header=f"orig header of {parts[0]}",
                start=int(parts[1]),
                end=int(parts[2]),
                seq=seq,
            )
        )
    return frags


# ---------------------------------------------------------------------------
# node-id sanitisation
# ---------------------------------------------------------------------------


def test_node_id_for_key_is_xml_safe():
    # '#' and '+' are not valid in XML IDs (NCNames) — they become '_'
    node = _node_id_for_key("SEQ1#11#260#+")
    assert node == "rna_SEQ1_11_260__"
    assert node.isidentifier() or all(c.isalnum() or c in "_-." for c in node)
    # a key starting with a digit still yields a valid NCName (rna_ prefix)
    assert _node_id_for_key("1#2#3#+").startswith("rna_")


# ---------------------------------------------------------------------------
# graph construction
# ---------------------------------------------------------------------------


def test_build_network_nodes_and_membership_edges(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            _line("SEQ3#1#20#+", "12.0", "2.1", "2"),
        ],
    )
    graph, counts, summaries = build_network(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+",
    ))

    assert counts["rna_nodes"] == 3
    assert counts["cluster_nodes"] == 2
    assert counts["membership_edges"] == 3
    assert counts["cluster_link_edges"] == 0

    rna = graph.nodes[_node_id_for_key("SEQ1#1#20#+")]
    assert rna["node_type"] == "rna"
    assert rna["fragment_key"] == "SEQ1#1#20#+"
    assert rna["orig_id"] == "SEQ1"
    assert rna["start"] == 1 and rna["end"] == 20 and rna["strand"] == "+"
    assert rna["seq_len"] == 20

    clus1 = graph.nodes["cluster_1"]
    assert clus1["node_type"] == "cluster"
    assert clus1["cluster_index"] == "1"
    assert clus1["n_members"] == 2

    # membership edge carries the cmsearch evidence
    edge = graph[_node_id_for_key("SEQ1#1#20#+")]["cluster_1"]
    assert len(edge) == 1
    (_, attrs), = edge.items()
    assert attrs["edge_type"] == "membership"
    assert attrs["bitscore"] == 30.0
    assert attrs["evalue"] == 1e-05
    assert attrs["candidate"] == "1.1"

    assert summaries["1"]["members"] == 2
    assert summaries["1"]["source_candidate"] == "1.1"


def test_build_network_resolves_hit_coordinate_keys(tmp_path):
    """Regression: partition rows are keyed with cmsearch HIT coordinates
    (``SEQ<idx>#<hit_start>#<hit_end>#<strand>``), not the fragment window
    coordinates — the fragment attributes must still be attached."""
    coll = _make_collect(
        tmp_path,
        [
            # window fragment is SEQ10#1#100#+; the hit starts at 26
            _line("SEQ10#26#69#+", "35.9", "1.73", "1"),
        ],
    )
    frags = [
        Fragment(
            frag_id="1", key="SEQ10#1#100#+", seq_idx=10, seq_id="SEQ10",
            header="h1", start=1, end=100, seq="ACGU" * 25,
        ),
    ]
    graph, counts, _ = build_network(coll, frags)

    node = graph.nodes[_node_id_for_key("SEQ10#26#69#+")]
    assert node["node_type"] == "rna"
    # full fragment attributes, not a minimal node
    assert node["orig_id"] == "SEQ10"
    assert node["start"] == 1 and node["end"] == 100
    assert node["seq_len"] == 100
    assert counts["rna_nodes"] == 1


def test_build_network_overlapping_windows_pick_containing(tmp_path):
    """One source sequence with two overlapping windows: the partition key
    resolves to the window whose coordinates overlap the hit most."""
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ10#110#140#+", "30.0", "1.1", "1"),  # inside 2nd window
            _line("SEQ10#10#40#+", "28.0", "1.1", "1"),    # inside 1st window
        ],
    )
    frags = [
        Fragment(
            frag_id="1", key="SEQ10#1#100#+", seq_idx=10, seq_id="SEQ10",
            header="h1", start=1, end=100, seq="ACGU" * 25,
        ),
        Fragment(
            frag_id="2", key="SEQ10#50#150#+", seq_idx=10, seq_id="SEQ10",
            header="h2", start=50, end=150, seq="ACGU" * 25,
        ),
    ]
    graph, _, _ = build_network(coll, frags)

    n1 = graph.nodes[_node_id_for_key("SEQ10#110#140#+")]
    n2 = graph.nodes[_node_id_for_key("SEQ10#10#40#+")]
    assert (n1["start"], n1["end"]) == (50, 150)   # second window
    assert (n2["start"], n2["end"]) == (1, 100)    # first window


def test_build_network_source_candidate_dominance_and_ties(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            # cluster 1: candidate 1.1 dominates (3 vs 1)
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            _line("SEQ3#1#20#+", "26.0", "1.1", "1"),
            _line("SEQ4#1#20#+", "24.0", "1.2", "1"),
            # cluster 2: tie -> lowest R.I key wins
            _line("SEQ5#1#20#+", "22.0", "1.2", "2"),
            _line("SEQ6#1#20#+", "21.0", "1.1", "2"),
        ],
    )
    _, _, summaries = build_network(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+", "SEQ4#1#20#+",
        "SEQ5#1#20#+", "SEQ6#1#20#+",
    ))
    assert summaries["1"]["source_candidate"] == "1.1"
    assert summaries["1"]["merged_candidates"] == "1.1;1.2"
    assert summaries["2"]["source_candidate"] == "1.1"  # tie broken by key


def test_build_network_cluster_link_edges(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            # candidate 1.1 splits across clusters 1 (2 hits) and 2 (1 hit)
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            _line("SEQ3#1#20#+", "26.0", "1.1", "2"),
            # candidate 2.1 stays within cluster 1 — no link edge
            _line("SEQ4#1#20#+", "24.0", "2.1", "1"),
        ],
    )
    graph, counts, _ = build_network(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+", "SEQ4#1#20#+",
    ))

    assert counts["cluster_link_edges"] == 1
    links = graph["cluster_1"]["cluster_2"]
    assert len(links) == 1
    (_, attrs), = links.items()
    assert attrs["edge_type"] == "candidate_link"
    assert attrs["candidate"] == "1.1"
    assert attrs["weight"] == 1  # min(2 hits, 1 hit)


def test_build_network_multiple_candidates_same_pair(tmp_path):
    """Two candidates splitting the same cluster pair -> two parallel edges
    (the graph is a MultiGraph)."""
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "2"),
            _line("SEQ3#1#20#+", "26.0", "1.2", "1"),
            _line("SEQ4#1#20#+", "24.0", "1.2", "2"),
        ],
    )
    graph, counts, _ = build_network(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+", "SEQ4#1#20#+",
    ))
    assert counts["cluster_link_edges"] == 2
    assert len(graph["cluster_1"]["cluster_2"]) == 2


def test_build_network_r2r_svg_attribute(tmp_path):
    coll = _make_collect(tmp_path, [_line("SEQ1#1#20#+", "30.0", "1.1", "1")])
    graph, _, _ = build_network(
        coll, _frags("SEQ1#1#20#+"),
        r2r_diagrams={"1": Path("/some/r2r/cluster_1.svg")},
    )
    assert graph.nodes["cluster_1"]["r2r_svg"] == "/some/r2r/cluster_1.svg"


def test_build_network_unknown_fragment_key(tmp_path):
    """A partition key missing from the fragment table still gets a node
    (minimal attributes) instead of crashing."""
    coll = _make_collect(tmp_path, [_line("SEQ9#1#20#+", "30.0", "1.1", "1")])
    graph, counts, _ = build_network(coll, [])  # empty fragment table
    assert counts["rna_nodes"] == 1
    node = graph.nodes[_node_id_for_key("SEQ9#1#20#+")]
    assert node["fragment_key"] == "SEQ9#1#20#+"
    assert "orig_id" not in node


def test_build_network_empty_partition(tmp_path):
    coll = _make_collect(tmp_path, [])
    graph, counts, summaries = build_network(coll, [])
    assert counts == {
        "rna_nodes": 0, "cluster_nodes": 0,
        "membership_edges": 0, "cluster_link_edges": 0,
    }
    assert summaries == {}
    assert len(graph.nodes) == 0


def test_build_network_missing_partition_file(tmp_path):
    coll = _make_collect(tmp_path, [])
    coll.final_hard_merged.unlink()
    graph, counts, _ = build_network(coll, [])
    assert counts["rna_nodes"] == 0
    assert len(graph.nodes) == 0


def test_build_network_unparsable_scores(tmp_path):
    """'-' evalues / non-numeric bitscores are omitted, not crashes."""
    coll = _make_collect(tmp_path, ["SEQ1#1#20#+ - - 1.1 1.1 1"])
    graph, counts, _ = build_network(coll, _frags("SEQ1#1#20#+"))
    (_, attrs), = graph[
        _node_id_for_key("SEQ1#1#20#+")]["cluster_1"].items()
    assert "bitscore" not in attrs
    assert "evalue" not in attrs


# ---------------------------------------------------------------------------
# stage orchestration: files, marker, resume
# ---------------------------------------------------------------------------


def test_run_network_stage_writes_files(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            _line("SEQ3#1#20#+", "26.0", "1.1", "2"),
        ],
    )
    outdir = tmp_path / "network"
    res = run_network_stage(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+"), outdir)

    assert res.graphml == outdir / "network.graphml"
    assert res.graphml.exists() and res.graphml.stat().st_size > 0
    assert res.stats.exists()
    assert (outdir / ".network.done").exists()
    assert res.n_rna_nodes == 3
    assert res.n_cluster_nodes == 2
    assert res.n_membership_edges == 3
    assert res.n_cluster_link_edges == 1
    assert res.n_edges == 4

    # the GraphML is readable and carries the same graph
    graph = nx.read_graphml(res.graphml)
    assert len(graph.nodes) == 5
    assert len(graph.edges) == 4
    stats_text = res.stats.read_text()
    assert "rna_nodes: 3" in stats_text
    assert "cluster_link_edges: 1" in stats_text
    assert "cluster 1: members=2" in stats_text


def test_run_network_stage_resume(tmp_path):
    coll = _make_collect(tmp_path, [_line("SEQ1#1#20#+", "30.0", "1.1", "1")])
    outdir = tmp_path / "network"
    run_network_stage(coll, _frags("SEQ1#1#20#+"), outdir)

    # wipe the graphml but keep the marker -> resume still short-circuits
    # only when BOTH marker and graphml exist; with the marker alone the
    # stage re-runs
    (outdir / "network.graphml").unlink()
    res = run_network_stage(coll, _frags("SEQ1#1#20#+"), outdir)
    assert res.graphml.exists()

    # marker + graphml present -> skip, counts reconstructed from the file
    res2 = run_network_stage(coll, _frags("SEQ1#1#20#+"), outdir)
    assert res2.n_rna_nodes == 1
    assert res2.n_membership_edges == 1
    assert res2.n_cluster_nodes == 1


def test_run_network_stage_force_redoes(tmp_path):
    coll = _make_collect(tmp_path, [_line("SEQ1#1#20#+", "30.0", "1.1", "1")])
    outdir = tmp_path / "network"
    run_network_stage(coll, _frags("SEQ1#1#20#+"), outdir)
    marker = outdir / ".network.done"
    old_mtime = marker.stat().st_mtime_ns
    res = run_network_stage(coll, _frags("SEQ1#1#20#+"), outdir, force=True)
    assert res.graphml.exists()
    assert marker.stat().st_mtime_ns >= old_mtime