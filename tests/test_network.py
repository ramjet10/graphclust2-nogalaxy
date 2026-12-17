"""Tests for the RNA/cluster relatedness-network stage.

Unit tier only (no external binaries): graph construction from synthetic
partition files, relatedness signals (hybrid fragments, overlap matrix),
GraphML + CSV export, resume markers.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import networkx as nx
import pytest

from graphclust2.stages.collect import CollectResult
from graphclust2.stages.network import (
    _candidate_cluster_map,
    _node_id_for_key,
    _read_overlap_matrix,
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


def _write_soft(coll: CollectResult, lines: list[str]) -> None:
    """Write a synthetic ``final_partition.soft`` (key bits eval cand cand
    soft-idx — same layout as the real one)."""
    coll.final_soft.parent.mkdir(parents=True, exist_ok=True)
    coll.final_soft.write_text("".join(line + "\n" for line in lines))


def _soft_line(key: str, cand: str, bitscore: str = "30.0") -> str:
    return f"{key} {bitscore} 1e-05 {cand} {cand} 1"


def _write_overlap_map(coll: CollectResult, groups: list[str]) -> None:
    """Write a synthetic ``final_overlap.map`` (one tab/space-separated
    merge group per line: parent first)."""
    coll.final_overlap_map.parent.mkdir(parents=True, exist_ok=True)
    coll.final_overlap_map.write_text(
        "".join(" ".join(g.split()) + "\n" for g in groups)
    )


def _write_matrix(coll: CollectResult, keys: list[str],
                  rows: dict[str, dict[str, str]]) -> None:
    """Write a synthetic ``final_overlap.matrix`` in the real layout
    (``# MODEL`` header, ``MODEL CLASS`` line, ``key 0 cells...`` rows)."""
    coll.final_overlap_matrix.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# MODEL " + " ".join(keys),
             "MODEL CLASS " + " ".join("0" for _ in keys)]
    for row_key in keys:
        cells = [rows.get(row_key, {}).get(col_key, "0") for col_key in keys]
        lines.append(row_key + " 0 " + " ".join(cells))
    coll.final_overlap_matrix.write_text("\n".join(lines) + "\n")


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
        "hybrid_link_edges": 0, "overlap_link_edges": 0,
        "hybrid_fragments": 0, "hybrid_flagged_nodes": 0,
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
# relatedness signals: hybrid fragments + candidate overlap
# ---------------------------------------------------------------------------


def test_hybrid_link_edges_and_node_flags(tmp_path):
    """Fragments whose soft hits include candidates of two final clusters
    produce a hybrid_link edge; graph members get the node flags.  The
    overlap map extends the candidate->cluster map to candidates whose hits
    were all pruned (1.9 here)."""
    coll = _make_collect(
        tmp_path,
        [
            # cluster 1 (rep 1.1, source 1.1): origins 1.1 and 1.5
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            _line("SEQ3#1#20#+", "26.0", "1.1", "1"),
            # cluster 2 (rep 2.1, source 2.1)
            _line("SEQ4#1#20#+", "24.0", "2.1", "2"),
            _line("SEQ6#1#20#+", "22.0", "2.1", "2"),
        ],
    )
    # 1.5 and 1.9 merged into cluster 1; 1.9 has no surviving hard hit
    _write_overlap_map(coll, ["1.1 1.1 1.5 1.9", "2.1 2.1"])
    _write_soft(
        coll,
        [
            # SEQ1: source CMs of both clusters -> hybrid + source-only
            _soft_line("SEQ1#1#20#+", "1.1"),
            _soft_line("SEQ1#1#20#+", "2.1"),
            # SEQ3: 1.5 (non-source) + 2.1 -> hybrid, not source-only
            _soft_line("SEQ3#1#20#+", "1.5"),
            _soft_line("SEQ3#1#20#+", "2.1"),
            # SEQ5: both candidates map to cluster 1 -> not a hybrid
            _soft_line("SEQ5#1#20#+", "1.5"),
            _soft_line("SEQ5#1#20#+", "1.9"),
            # SEQ8: hybrid but pruned from the hard partition -> weights
            # only, no node flag
            _soft_line("SEQ8#5#25#+", "1.1"),
            _soft_line("SEQ8#5#25#+", "2.1"),
        ],
    )
    graph, counts, _ = build_network(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+", "SEQ4#1#20#+",
        "SEQ6#1#20#+",
    ))

    assert counts["hybrid_link_edges"] == 1
    assert counts["hybrid_fragments"] == 3       # SEQ1, SEQ3, SEQ8
    assert counts["hybrid_flagged_nodes"] == 2   # SEQ1, SEQ3 (in the graph)

    links = graph["cluster_1"]["cluster_2"]
    (_, attrs), = links.items()
    assert attrs["edge_type"] == "hybrid_link"
    assert attrs["weight"] == 3
    # SEQ1 and SEQ8 both hit the source CMs of both clusters (SEQ8 is
    # pruned from the hard partition but still counts in the weights)
    assert attrs["source_only_weight"] == 2

    n1 = graph.nodes[_node_id_for_key("SEQ1#1#20#+")]
    assert n1["hybrid"] is True
    assert n1["hybrid_clusters"] == "1;2"
    # unflagged members carry no hybrid attributes
    assert "hybrid" not in graph.nodes[_node_id_for_key("SEQ2#1#20#+")]
    assert "hybrid" not in graph.nodes[_node_id_for_key("SEQ4#1#20#+")]


def test_overlap_link_edges(tmp_path):
    """Candidate CM pairs across clusters with symmetric overlap >= the
    threshold produce overlap_link edges with pair counts and fractions."""
    coll = _make_collect(
        tmp_path,
        [
            # cluster 1: source 1.1, merged candidate 1.2
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "1"),
            # cluster 2: source 2.1, merged candidate 2.2
            _line("SEQ3#1#20#+", "26.0", "2.1", "2"),
            _line("SEQ4#1#20#+", "24.0", "2.1", "2"),
            # cluster 3: unrelated (all overlaps 0)
            _line("SEQ5#1#20#+", "22.0", "3.1", "3"),
        ],
    )
    # 1.2 / 2.2 are merged candidates with no surviving hard hits — the
    # overlap map extends the candidate->cluster map to them
    _write_overlap_map(coll, ["1.1 1.1 1.2", "2.1 2.1 2.2", "3.1 3.1"])
    _write_matrix(
        coll,
        ["1.1", "1.2", "2.1", "2.2", "3.1"],
        {
            # symmetric 1.1<->2.1 = max(0.8, 0.6) = 0.8; 1.2<->2.1 = 0.5
            "1.1": {"2.1": "0.8(8/10)", "2.2": "0.2(2/10)"},
            "1.2": {"2.1": "0.5(5/10)", "2.2": "0.1(1/10)"},
            "2.1": {"1.1": "0.6(6/10)"},
            "2.2": {"1.1": "0.1(1/10)"},
        },
    )
    graph, counts, _ = build_network(coll, _frags(
        "SEQ1#1#20#+", "SEQ2#1#20#+", "SEQ3#1#20#+", "SEQ4#1#20#+",
        "SEQ5#1#20#+",
    ))

    assert counts["overlap_link_edges"] == 1
    links = graph["cluster_1"]["cluster_2"]
    (_, attrs), = links.items()
    assert attrs["edge_type"] == "overlap_link"
    assert attrs["weight"] == 2          # (1.1,2.1) and (1.2,2.1) qualify
    assert attrs["max_frac"] == 0.8     # best symmetric overlap seen
    assert attrs["source_max_frac"] == 0.8  # source CMs 1.1 vs 2.1
    # cluster 3 stays unlinked
    assert not graph.has_edge("cluster_1", "cluster_3")
    assert not graph.has_edge("cluster_2", "cluster_3")

    # a stricter threshold keeps only the (1.1,2.1) pair (frac 0.8); the
    # (1.2,2.1) pair at 0.5 drops out
    graph2, counts2, _ = build_network(
        coll, _frags("SEQ1#1#20#+"), overlap_min_frac=0.6,
    )
    assert counts2["overlap_link_edges"] == 1
    (_, attrs2), = graph2["cluster_1"]["cluster_2"].items()
    assert attrs2["weight"] == 1


def test_overlap_link_threshold_suppresses_low_overlap(tmp_path):
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "2.1", "2"),
        ],
    )
    _write_matrix(
        coll, ["1.1", "2.1"],
        {"1.1": {"2.1": "0.4(4/10)"}, "2.1": {"1.1": "0.1(1/10)"}},
    )
    _, counts, _ = build_network(coll, _frags("SEQ1#1#20#+", "SEQ2#1#20#+"))
    assert counts["overlap_link_edges"] == 0  # symmetric max 0.4 < 0.5


def test_relatedness_inputs_missing_skip_gracefully(tmp_path, caplog):
    """No soft partition / overlap matrix on disk (hand-rolled results):
    warn, emit no relatedness edges, keep the membership graph."""
    coll = _make_collect(
        tmp_path, [_line("SEQ1#1#20#+", "30.0", "1.1", "1")]
    )
    with caplog.at_level("WARNING"):
        graph, counts, _ = build_network(coll, _frags("SEQ1#1#20#+"))
    assert counts["membership_edges"] == 1
    assert counts["hybrid_link_edges"] == 0
    assert counts["overlap_link_edges"] == 0
    assert "no hybrid_link edges" in caplog.text
    assert "no overlap_link edges" in caplog.text


def test_candidate_cluster_map_resolution_and_extension(tmp_path):
    """_candidate_cluster_map: most-frequent resolution for spanning
    candidates, overlap-map extension for pruned candidates, conflict and
    unknown-parent warnings."""
    from graphclust2.stages.network import _candidate_cluster_map

    cand_clus = {
        "1.9": Counter({"2": 2, "1": 1}),   # spans -> most frequent = 2
        "1.1": Counter({"1": 3}),
    }
    rep_clus = {
        "1.1": Counter({"1": 3}),
        "2.1": Counter({"2": 2}),
    }
    overlap_map = tmp_path / "final_overlap.map"
    overlap_map.write_text("1.1 1.1 1.9 1.5\n2.1 2.1\n9.9 9.9 x\n")
    m = _candidate_cluster_map(cand_clus, rep_clus, overlap_map)
    assert m["1.9"] == "2"    # hit-based mapping wins the conflict
    assert m["1.5"] == "1"    # overlap-map extension (no hard hits)
    assert m["2.1"] == "2"
    assert "x" not in m       # group 9.9 has no known final cluster


def test_candidate_cluster_map_missing_overlap_map(tmp_path):
    from graphclust2.stages.network import _candidate_cluster_map

    m = _candidate_cluster_map(
        {"1.1": Counter({"1": 2})}, {"1.1": Counter({"1": 2})},
        tmp_path / "does_not_exist.map",
    )
    assert m == {"1.1": "1"}


def test_read_overlap_matrix_parsing(tmp_path):
    path = tmp_path / "final_overlap.matrix"
    path.write_text(
        "# MODEL 1.1 1.2 2.1\n"
        "MODEL CLASS 0 0 0\n"
        "1.1 0 0 0.8(8/10) 0.0(0/10)\n"
        "1.2 0 0.3(3/10) 0 0\n"
        "2.1 0\n"                      # malformed row -> skipped
    )
    mat = _read_overlap_matrix(path)
    assert set(mat) == {"1.1", "1.2"}   # short row dropped
    assert mat["1.1"]["1.2"] == 0.8
    assert mat["1.1"]["2.1"] == 0.0
    assert mat["1.2"]["1.1"] == 0.3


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


def test_run_network_stage_writes_csv_exports(tmp_path):
    """The Cytoscape-friendly flat tables are written next to the GraphML:
    one edge row per (multi-)edge with the union attribute columns, and a
    node table joinable on ``id``."""
    import csv

    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "2"),
        ],
    )
    outdir = tmp_path / "network"
    res = run_network_stage(coll, _frags("SEQ1#1#20#+", "SEQ2#1#20#+"), outdir)

    assert res.edges_csv == outdir / "network_edges.csv"
    assert res.nodes_csv == outdir / "network_nodes.csv"
    assert res.edges_csv.exists() and res.nodes_csv.exists()

    with open(res.edges_csv, newline="") as fh:
        rows = list(csv.reader(fh))
    header, body = rows[0], rows[1:]
    assert header[:3] == ["source", "target", "edge_type"]
    assert header == [
        "source", "target", "edge_type", "weight", "candidate", "bitscore",
        "evalue", "source_only_weight", "max_frac", "source_max_frac",
    ]
    # 2 membership edges + 1 candidate_link edge
    assert len(body) == 3
    by_type = {r[header.index("edge_type")]: r for r in body}
    assert "membership" in by_type and "candidate_link" in by_type
    cand_row = by_type["candidate_link"]
    assert cand_row[header.index("weight")] == "1"
    assert cand_row[header.index("candidate")] == "1.1"
    # membership rows carry the cmsearch evidence, no link-only columns
    mem = [r for r in body if r[header.index("edge_type")] == "membership"][0]
    assert mem[header.index("bitscore")] == "30.0"
    assert mem[header.index("source_only_weight")] == ""

    with open(res.nodes_csv, newline="") as fh:
        node_rows = list(csv.DictReader(fh))
    ids = {r["id"] for r in node_rows}
    assert ids == {
        _node_id_for_key("SEQ1#1#20#+"), _node_id_for_key("SEQ2#1#20#+"),
        "cluster_1", "cluster_2",
    }
    clus_row = next(r for r in node_rows if r["id"] == "cluster_1")
    assert clus_row["node_type"] == "cluster"
    assert clus_row["n_members"] == "1"


def test_resume_rewrites_missing_csv_exports(tmp_path):
    """A pre-upgrade results directory (marker + GraphML but no CSVs) gets
    the flat tables back-filled from the stored graph on resume."""
    coll = _make_collect(
        tmp_path,
        [
            _line("SEQ1#1#20#+", "30.0", "1.1", "1"),
            _line("SEQ2#1#20#+", "28.0", "1.1", "2"),
        ],
    )
    outdir = tmp_path / "network"
    run_network_stage(coll, _frags("SEQ1#1#20#+", "SEQ2#1#20#+"), outdir)
    (outdir / "network_edges.csv").unlink()
    (outdir / "network_nodes.csv").unlink()

    res = run_network_stage(coll, _frags("SEQ1#1#20#+", "SEQ2#1#20#+"), outdir)
    assert res.edges_csv.exists() and res.nodes_csv.exists()
    assert res.n_membership_edges == 2
    assert res.n_cluster_link_edges == 1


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