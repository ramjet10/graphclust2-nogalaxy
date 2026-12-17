"""LocARNA best-subtree refinement — port of ``locARNAGraphClust.pl``.

For one candidate cluster (a per-fragment kernel-similarity tree from
:mod:`graphclust2.stages.tree` plus the cluster centre FASTA) this stage

1. enumerates the *maximal* induced subtrees with 3..7 leaves
   (``getSubtrees``),
2. runs LocARNA (``mlocarna``) on every maximal subtree and harvests its
   pairwise-alignment intermediates into ``SUBTREES/``
   (``intermediate_{subtree}_{i}.aln`` plus ``.subtree_ids``, ``.matrix``
   and RNAalifold ``.alifold`` artifacts),
3. scores every intermediate alignment (kernel-matrix submatrix average,
   LocARNA submatrix average, RNAalifold MFE, RNAz scores, mean pairwise
   identity, fragment-overlap flag) and ranks them by ``SCORE_SIMPLE``,
4. writes the ranking to ``bestSubtrees`` (column-aligned via ``makeCol``),
5. realigns the best subtree (``MODEL/model.tree.fa`` -> ``mlocarna``) and
   copies the winning alignment to ``MODEL/best_subtree.aln`` — the input of
   the cmfinder stage.

Reference: ``reference/GraphClust-1/galaxy_wrappers/LocARNAGraphClust/
locARNAGraphClust.pl`` (Galaxy tool ``locarna_best_subtree``).

Fixed configuration of the original (hardcoded, not ported as parameters):
subtree size 3..7, ``tree_type=3``, ``model_type=5``, ``use_sim_tree=0``,
``use_prob_alig=0``, ``skip_unstable=0``.

Fidelity notes
--------------
* ``foldFasta.pl`` / the ``dp/`` dot plots are **skipped**: ViennaRNA 2.6.4
  never writes the ``tmp_dp.ps`` files the original expects, so ``foldFasta.pl``
  dies there; its ``system()`` return value is unchecked, the script continues
  and ``dp/`` stays empty — every ``ln -f dp/$key ...`` guard is then false.
  Probe-verified: ``mlocarna`` overwrites anything in ``<tgtdir>/input/`` and
  produces byte-identical results with and without pre-existing files, so the
  hard-links are a dead code path.  The ``input/`` directories are still
  created exactly like the original.
* ``scoreAln.pl -f CLUSTALW -s mpi`` is ported in-process
  (``score_aln_mpi``), including its ``{counter}.{name}`` key scheme — for
  multi-block CLUSTALW files the original double-counts rows, which this port
  reproduces bit-for-bit.
* perl's ``glob("SUBTREES/*.aln")`` yields filesystem order; the port uses
  ``sorted()`` for determinism (only affects tie-breaking, and perl's sort is
  itself unstable).
* the RNAalifold scratch directory (``alifold_$$``) becomes a unique
  ``tempfile.mkdtemp(dir=maligs.loc_new, prefix="alifold_")`` so subtree
  tasks can run in parallel; it is removed after every use, like the original.
* ``mlocarna`` stdout/stderr are captured into ``maligs.loc_new/log/{id}
  .locarna_call{,_err}`` instead of inheriting the job's stdout (the original
  does the same in its probabilistic branch); artifacts are unaffected.
* ``evalNode`` (only with ``evaluate=1``), ``subtree2Newick``,
  ``aln2alifold`` and the ``--treefile``/``--probabilistic`` mlocarna variants
  are dead code for this pipeline and not ported.
* ``makeCol`` rewrites ``bestSubtrees`` in place (the original's ``.col_$$``
  temp file is transient).
* ``allow_overlap`` keeps the *inverted* Galaxy semantics of ``$ARGV[4]``:
  the value is passed straight through as ``skip_overlap`` — overlapping
  subtrees are skipped only when it is truthy.
* ``mlocarna_center`` drops the original's ``--skip-pp``: LocARNA 2.0.1's
  ``--skip-pp`` path spawns ``locarna`` workers with tgtdir-relative input
  paths that fail to resolve (exit 255, probe-verified); without the flag the
  pair probs are computed inline — identical outcome, since none pre-exist.
* mlocarna 2.0.1 numbers ``intermediates/intermediate{N}.aln`` by internal
  node label (creation order), not by postorder rank as the original assumed;
  the harvest matches each in-range clade to the intermediate whose alignment
  names equal the clade's leafs (probe-verified on all test subtrees).
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from ..utils import ensure_dir, log, run_cmd
from .nspdk import fragment_overlap, read_fragments
from .premlocarna import (
    load_fasta_tables,
    make_col,
    numeric_sorted,
    read_subset,
    write_subset_fasta,
)

__all__ = [
    "MIN_SEQS",
    "MAX_SEQS",
    "TreeNode",
    "newick_tree_to_postorder2",
    "get_node_leafs",
    "get_subtrees",
    "read_clustalw_alignment",
    "read_clustalw_alnloh",
    "score_aln_mpi",
    "get_matrix_sum",
    "get_rnaz_scores",
    "check_node_overlap",
    "SubtreeNode",
    "node_score",
    "rank_subtrees",
    "get_node_info",
    "compute_tree_aligs_locp",
    "mlocarna_center",
    "run_locarna_best_subtree",
]

MIN_SEQS = 3
MAX_SEQS = 7
CLUSTER_ID = "MISS"

_MFE_RE = re.compile(r"\(\s*(\S+)\s*=")
_STRUCT_RE = re.compile(r"([\(\).]*)(.*)")
_FILE_FIELD_RES = (
    re.compile(r"intermediate_(\d+\.aln)"),
    re.compile(r"intermediate_(\d+_\d+\.aln)"),
)


def _perl_scalar(x: object) -> str:
    """Stringify like a perl scalar: integer-valued floats print without a
    decimal point (``0.0`` -> ``"0"``), strings verbatim."""
    if isinstance(x, float) and x.is_integer():
        return str(int(x))
    return str(x)


# ---------------------------------------------------------------------------
# newick parsing (port of newick_tree_to_postorder2 / getNodeLeafs /
# getSubtrees)
# ---------------------------------------------------------------------------


@dataclass
class TreeNode:
    """One node of the parsed tree (perl's anonymous hash entry)."""

    leaf: bool
    name: str | None = None  # leaf label (fragment id)
    branch: str | None = None  # branch length token (unused downstream)
    nleafs: int = 0
    childs: list[int] = field(default_factory=list)
    names: list[str] = field(default_factory=list)  # leaf names below here


def newick_tree_to_postorder2(tree_str: str) -> dict[int, TreeNode]:
    """Port of ``newick_tree_to_postorder2`` — character scanner assigning
    preorder ids (``(`` and leaf tokens each increment ``preID``).

    The returned postorder list of the original is unused by its callers and
    omitted.  Branch lengths and internal-node labels (e.g. ``)16:1286.222``
    in LocARNA's ``result.tree``) are parsed but not stored meaningfully;
    node 0 being *falsy* in perl's ``if ($l)`` attach check is reproduced
    (the root is never attached to a parent, which is correct).
    """
    tree = re.sub(r";$", "", tree_str)  # perl: s/;$//

    brcount = 0
    pre_id = -1
    last: list[int] = []
    nodes: dict[int, TreeNode] = {}

    i = 0
    n = len(tree)
    # NOTE: the original is a perl ``for`` loop — $i advances by 1 on every
    # character *plus* the token skips below; the increments here mirror that
    while i < n:
        c = tree[i]

        if c == "(":
            brcount += 1
            pre_id += 1
            last.append(pre_id)
            nodes[pre_id] = TreeNode(leaf=False)
            i += 1

        elif c == ")":
            l = last.pop() if last else None
            if l:  # perl: node 0 is falsy -> never attached (root case)
                parent = nodes[last[-1]]
                parent.childs.append(l)
                parent.names.extend(nodes[l].names)
                parent.nleafs += len(nodes[l].names)

            # parse (and discard) the branch-length token after ')'
            rest = tree[i + 1 :]
            t = ""
            m = re.match(r"([^(),]+)", rest)
            if m:
                t = m.group(1)
                m2 = re.search(r":(.*)", t)
                if m2 and l is not None:
                    nodes[l].branch = m2.group(1)
            i += 1 + len(t)

            brcount -= 1
            if brcount < 0:
                raise ValueError("Parse error in tree.")

        elif c == ",":
            i += 1  # ignored, as in the original

        else:
            rest = tree[i:]
            m = re.match(r"([^(),]+)", rest)
            if not m:  # cannot happen for well-formed input
                raise ValueError("Parse error in tree.")
            t = m.group(1)
            parts = t.split(":")
            token = parts[0]
            length = parts[1] if len(parts) > 1 else None
            if not token:
                m2 = re.search(r":(.*)", t)
                length = m2.group(1) if m2 else None

            if token:
                pre_id += 1
                nodes[pre_id] = TreeNode(leaf=True, name=token, branch=length)
                # perl: $last[$#last] is undef for a bare single-leaf tree
                # (a 1-sequence candidate cluster); $tree{undef} autovivifies
                # a dummy "" parent that no caller ever queries, so the leaf
                # simply stays unattached — reproduce by skipping the attach
                if last:
                    parent = nodes[last[-1]]
                    parent.childs.append(pre_id)
                    parent.names.append(token)
                    parent.nleafs += 1

            i += len(t)  # perl: for-loop $i++ plus (length $t) - 1

    return nodes


def get_node_leafs(
    tree: dict[int, TreeNode], node_id: int
) -> tuple[list[str], list[int]]:
    """Port of ``getNodeLeafs`` — ``(leaf names, node ids)`` in postorder.

    The original assumes a strictly binary tree (it only ever visits
    ``$childs[0]``/``$childs[1]``); the port raises instead of recursing into
    undefined children.
    """
    node = tree[node_id]
    if node.leaf:
        return [node.name], [node_id]  # type: ignore[list-item]

    childs = node.childs
    if len(childs) != 2:
        raise ValueError(
            f"Node {node_id} has {len(childs)} children — the original "
            "parser assumes a binary tree."
        )

    leafs: list[str] = []
    ids: list[int] = []
    child_leafs, child_nodes = get_node_leafs(tree, childs[0])
    leafs.extend(child_leafs)
    ids.extend(child_nodes)
    child_leafs, child_nodes = get_node_leafs(tree, childs[1])
    leafs.extend(child_leafs)
    ids.extend(child_nodes)
    ids.append(node_id)
    return leafs, ids


def get_subtrees(
    tree: dict[int, TreeNode], min_seqs: int = MIN_SEQS, max_seqs: int = MAX_SEQS
) -> dict[int, int]:
    """Port of ``getSubtrees`` — map node -> maximal-subtree root.

    Iterating ids in numeric order, an unused internal node whose leaf count
    is in range becomes a maximal-subtree root (``used[id] = id``); all its
    in-range internal descendants are marked with the root's id.  Callers
    select maximal subtrees via ``value == key``.
    """
    used: dict[int, int] = {}

    for node_id in sorted(tree.keys()):
        if node_id in used:
            continue
        node = tree[node_id]
        if node.leaf or not (min_seqs <= node.nleafs <= max_seqs):
            continue

        log.debug("use Node %s", node_id)
        used[node_id] = node_id
        _, sub_nodes = get_node_leafs(tree, node_id)
        for sub in sub_nodes:
            sub_node = tree[sub]
            if (
                not sub_node.leaf
                and sub not in used
                and min_seqs <= sub_node.nleafs <= max_seqs
            ):
                used[sub] = node_id

    return used


# ---------------------------------------------------------------------------
# CLUSTALW reading
# ---------------------------------------------------------------------------


def read_clustalw_alignment(
    text: str,
) -> tuple[dict[str, str], list[str], bool]:
    """Port of ``read_clustalw_alignment`` — ``(%aln, \\@names, $header)``.

    An optional leading ``/^CLUSTAL/`` line is consumed as header; remaining
    ``name seq`` lines are concatenated per name in first-appearance order.
    Blank and ``*``-consensus lines never match and are skipped.
    """
    lines = text.splitlines()
    idx = 0
    header = False
    if idx < len(lines) and re.match(r"^CLUSTAL", lines[idx]):
        header = True
        idx += 1

    aln: dict[str, str] = {}
    names: list[str] = []
    rx = re.compile(r"^([^\s]+)\s+(.+)")
    while idx < len(lines):
        m = rx.match(lines[idx])
        idx += 1
        if m:
            name, seq = m.group(1), m.group(2)
            if name not in aln:
                names.append(name)
            aln[name] = aln.get(name, "") + seq

    return aln, names, header


@dataclass
class AlnEntry:
    name: str
    seq: str


def read_clustalw_alnloh(aln_filename: str | Path) -> list[AlnEntry]:
    """Port of ``read_clustalw_alnloh`` — list of ``{name, seq}`` entries."""
    aln_filename = Path(aln_filename)
    with open(aln_filename) as fh:
        text = fh.read()
    aln, names, header = read_clustalw_alignment(text)

    if not header:
        raise ValueError(f"Missing CLUSTAL header in {aln_filename}.")

    return [AlnEntry(name=name, seq=aln[name]) for name in names]


# ---------------------------------------------------------------------------
# scoreAln.pl port (mean pairwise identity)
# ---------------------------------------------------------------------------


def score_aln_mpi(aln_path: str | Path) -> str | int:
    """Port of ``scoreAln.pl -i FILE -f CLUSTALW -s mpi``.

    Returns the ``sprintf "%.4f"`` string like the original's stdout (or the
    integer ``1`` when the alignment yields no comparable column pairs —
    the original's readpipe-fallback value).

    The CLUSTALW reader is reproduced exactly, including the
    ``{line_counter}.{name}`` key scheme: with multiple alignment blocks the
    same sequence gets several distinct (shorter) keys and the original's MPI
    degenerates — a faithful reproduction of the latent bug.
    """
    seqs: dict[str, str] = {}
    cnt = 0
    with open(aln_path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if re.match(r"^\s*CLUSTAL\sW\s*$", line):
                continue
            if re.match(r"^\s*$", line):
                cnt = 0  # blank line "resets" the counter in the original
                continue
            if re.match(r"^\s*[\*\s]+\s*$", line):
                continue
            m = re.match(r"^\s*(\S*)\s+(\S*)\s*$", line)
            if m:
                cnt += 1
                key = f"{cnt}.{m.group(1)}"
                seqs[key] = seqs.get(key, "") + re.sub(r"\s", "", m.group(2))

    if not seqs:
        return 1

    keys = sorted(seqs.keys())
    aln = [seqs[k] for k in keys]

    pairs = 0
    matches = 0
    length = len(aln[0])
    for i in range(len(aln)):
        for j in range(i + 1, len(aln)):
            si, sj = aln[i], aln[j]
            for k in range(length):
                a, b = si[k], sj[k]
                if a != "-" or b != "-":
                    if a == b:
                        matches += 1
                    pairs += 1

    if pairs == 0:
        # perl: sprintf("%.4f", 0/0) -> "nan"/"inf"; unreachable in practice
        raise ValueError(f"Alignment {aln_path} has no comparable columns.")
    return f"{matches / pairs:.4f}"


# ---------------------------------------------------------------------------
# matrix / RNAz / overlap scoring
# ---------------------------------------------------------------------------


def get_matrix_sum(mat_file: str | Path, idx: Sequence[int]) -> float:
    """Port of ``getMatrixSum`` — mean of the submatrix selected by ``idx``
    (diagonal included, ``idx`` sorted numerically as in the original)."""
    rows: list[list[str]] = []
    with open(mat_file) as fh:
        for line in fh:
            rows.append(line.split())  # perl: split(" ") collapses whitespace

    idx = sorted(idx)
    if not idx:
        # defensive: perl would divide by zero here; an empty index means the
        # caller selected nothing (e.g. stale intermediates) — score 0
        return 0.0
    sum_all = 0.0
    for i in idx:
        # perl yields an empty slice (-> numeric 0) for missing rows/columns
        row = rows[i] if i < len(rows) else []
        sum_all += sum(float(row[j]) if j < len(row) else 0.0 for j in idx)
    return sum_all / len(idx)


_RNAZ_FIELDS = (
    ("Mean pairwise identity:", r"Mean pairwise identity:\s+(\S+)"),
    ("Shannon entropy", r"Shannon entropy:\s+(\S+)"),
    ("G+C content", r"G\+C content:\s+(\S+)"),
    ("Mean single sequence MFE", r"Mean single sequence MFE:\s+(\S+)"),
    ("Consensus MFE", r"Consensus MFE:\s+(\S+)"),
    ("Energy contribution", r"Energy contribution:\s+(\S+)"),
    ("Covariance contribution", r"Covariance contribution:\s+(\S+)"),
    ("Combinations/Pair", r"Combinations\/Pair:\s+(\S+)"),
    ("Mean z-score", r"Mean z-score:\s+(\S+)"),
    ("Structure conservation index", r"Structure conservation index:\s+(\S+)"),
    ("SVM RNA-class probability", r"SVM RNA-class probability:\s+(\S+)"),
)


def get_rnaz_scores(
    aln_file: str | Path,
    rnaz_path: str = "RNAz",
    rnaz_opts: str = "-n",
    cwd: str | Path | None = None,
) -> list[str]:
    """Port of ``getRNAzScores`` — the 11 score fields as strings.

    Order: mean pairwise identity, Shannon entropy, G+C content, mean single
    sequence MFE, consensus MFE, energy contribution, covariance
    contribution, combinations/pair, mean z-score, RNAz SCI, SVM RNA-class
    probability.  Dies (``RuntimeError``) on unparseable output, like the
    original; a missing ``RNAz`` binary counts as empty output.
    """
    try:
        result = run_cmd(
            [rnaz_path, rnaz_opts, str(aln_file)],
            cwd=cwd,
            capture=True,
            check=False,
        )
        call = result.stdout
    except FileNotFoundError:
        call = ""

    scores = ["0"] * 11
    if not re.search(_RNAZ_FIELDS[0][1], call):
        raise RuntimeError(f"Error! Unexpected RNAz output:\n{call}\n")
    # perl keeps a stale $1 when a later chained pattern fails (it reuses the
    # capture of the last successful match); RNAz always emits all fields, so
    # the carry-over below only ever matters for malformed input
    last: str | None = None
    for i, (_, pattern) in enumerate(_RNAZ_FIELDS):
        m = re.search(pattern, call)
        if m:
            last = m.group(1)
            scores[i] = last
        elif last is not None:
            scores[i] = last
    return scores


def check_node_overlap(
    node_ids: Sequence[str], id_map_file: str | Path, black_overlap: float
) -> int:
    """Port of ``check_node_overlap`` — 1 if any two fragments of the node
    overlap by at least ``black_overlap`` (strand ignored), else 0."""
    frags = read_fragments(id_map_file)
    # perl hash keys are strings: "16" and 16 are the same key
    id2frag = {str(f.value): f for f in frags}

    node_frags = [id2frag[key] for key in node_ids]
    node_frags.sort(key=lambda f: f.seqid)
    ols = fragment_overlap(node_frags, node_frags, black_overlap, True)
    return 1 if ols else 0


# ---------------------------------------------------------------------------
# subtree ranking (port of rankSubtrees / NodeScore / getNodeInfo)
# ---------------------------------------------------------------------------


@dataclass
class SubtreeNode:
    """One ranked intermediate alignment (perl's ``%node`` hash)."""

    file: str
    names: list[str] = field(default_factory=list)
    nleafs: int = 0
    branchsum: int = 0
    branch: int = 0
    density: int = 0
    nodeid: int = 0
    # scores (filled by node_score)
    sci: float = 0.0
    cov_ei: float = 1.0
    mfe: object = 0  # int 0 | str (alifold/RNAz) | float 0.0
    mpi: object = 1  # int 1 | str ("%.4f")
    rel: list = field(default_factory=lambda: [1, 1, 1, 1])
    rnaz: list[str] = field(default_factory=lambda: ["1"] * 11)
    score: float = 0.0
    score_old: float = 0.0
    centerc: int = 0
    len_mean: int = 0
    len_sd: int = 0
    len_aln: int = 0
    svm: int = 0
    overlap: int = 0
    gl_hit: int = 0
    score_loc: object = 1  # int 1 | float
    size_bal: float = 0.0
    score_simple: float = 0.0
    # evaluation fields (evaluate=0 path)
    class_: list[str] = field(default_factory=list)
    qual: str = "0.0"
    qual_abs: str = "0.0"


def node_score(
    node: SubtreeNode,
    node_aln: Sequence[AlnEntry],
    tree_ids: Sequence[str],
    tree_matrix_file: str | Path,
    data_map_file: str | Path,
    cwd: str | Path | None = None,
) -> None:
    """Port of ``NodeScore`` — fills every score field of ``node`` in place.

    ``tree_ids`` are all leaf ids of the full tree (row/col order of
    ``tree_matrix_file``); ``node_aln`` is the parsed alignment.
    """
    node.sci = 0.0
    node.cov_ei = 1.0

    # --- alifold consensus MFE -------------------------------------------
    node.mfe = 0
    alifold_file = Path(node.file + ".alifold")
    if alifold_file.exists():
        alifold = alifold_file.read_text().split("\n")
        if len(alifold) > 2:
            m = _MFE_RE.search(alifold[2])
            if m:
                node.mfe = m.group(1)

    # --- MPI (scoreAln.pl port) ------------------------------------------
    mpi: object = 1
    try:
        mpi = score_aln_mpi(node.file)
    except (OSError, ValueError) as exc:  # perl: empty readpipe -> keep 1
        log.debug("scoreAln MPI failed for %s: %s", node.file, exc)
    node.mpi = mpi

    # --- REL (no producer in this pipeline; kept for fidelity) -----------
    node.rel = [1, 1, 1, 1]
    rel_file = Path(node.file + ".rel_signal")
    if rel_file.exists():
        rel_lines = rel_file.read_text().splitlines()
        if len(rel_lines) > 3:
            fields = rel_lines[3].split()
            if len(fields) > 1:
                node.rel = fields[1].split(":")

    # --- RNAz -------------------------------------------------------------
    node.rnaz = get_rnaz_scores(node.file, "RNAz", "-n", cwd=cwd)

    if float(node.mfe) >= 0 and float(node.rnaz[4]) < 0:
        node.mfe = node.rnaz[4]

    if (
        float(node.rnaz[3]) < 0
        and float(node.mfe) < 0
        and float(node.rnaz[6]) < 0
        and float(node.rnaz[5]) < 0
    ):
        node.sci = abs(float(node.mfe) / float(node.rnaz[3]))
    else:
        node.sci = 0.01
        node.mfe = 0.0

    if float(node.rnaz[6]) < 0:
        node.cov_ei = abs(float(node.rnaz[6])) ** 0.5
        if node.cov_ei < 1:
            node.cov_ei = 1.0

    # --- fixed/derived fields --------------------------------------------
    node.score = 0.0
    node.score_old = 0.0
    node.centerc = 0
    node.len_mean = 0
    node.len_sd = 0
    node.len_aln = len(node_aln[0].seq)
    node.svm = 0

    node.overlap = check_node_overlap(node.names, data_map_file, 0.1)
    node.gl_hit = 0

    # --- kernel-matrix submatrix score ------------------------------------
    tree_ids = numeric_sorted(tree_ids)
    leaf2idx = {tree_ids[i]: i for i in range(len(tree_ids))}
    leaf_idx = [leaf2idx[n] for n in node.names if n in leaf2idx]

    if not leaf_idx:
        # alignment names ∩ tree leaves = ∅ — the SUBTREES intermediates and
        # the tree come from different runs (stale state after an interrupted
        # or parameter-changed resume).  Score 0 and warn instead of crashing.
        log.warning(
            "node_score: none of the %d sequence(s) in %s match the tree "
            "leaf ids — stale intermediates? Deleting the round's "
            "maligs.loc_new/SUBTREES outputs and re-running fixes this.",
            len(node.names), node.file,
        )

    sc = get_matrix_sum(tree_matrix_file, leaf_idx)
    node.score = sc

    # --- LocARNA submatrix score ------------------------------------------
    node.score_loc = 1
    if Path(node.file + ".matrix").exists():
        sub_ids = read_subset(node.file + ".subtree_ids", 1)
        sub_ids = numeric_sorted(sub_ids)
        leaf2idx = {sub_ids[i]: i for i in range(len(sub_ids))}
        leaf_idx = [leaf2idx[n] for n in node.names if n in leaf2idx]
        sc_loc = get_matrix_sum(node.file + ".matrix", leaf_idx)
        node.score_loc = sc_loc

    # --- final score (tree_type == 3) -------------------------------------
    sc = sc / (node.nleafs - 1)
    node.size_bal = 1 / ((float(node.mpi) * 100) ** (1 / node.nleafs))
    node.score_simple = node.score_loc * node.size_bal * (node.sci**0.7) * node.cov_ei


def rank_subtrees(
    subtree_dir: str | Path,
    tree_str: str,
    tree_matrix_file: str | Path,
    data_map_file: str | Path,
    cwd: str | Path | None = None,
    evaluate: bool = False,
) -> list[SubtreeNode]:
    """Port of ``rankSubtrees`` — score every ``SUBTREES/*.aln``.

    With ``evaluate=False`` (the pipeline's ``in_eval_mode=0``) the CLASS is
    the alignment names and QUAL/QUAL_ABS are ``"0.0"``.
    """
    tree = newick_tree_to_postorder2(tree_str)
    childs2, _nodes2 = get_node_leafs(tree, 0)

    subtrees: list[SubtreeNode] = []
    for path in sorted(Path(subtree_dir).glob("*.aln")):
        aln = read_clustalw_alnloh(path)
        node = SubtreeNode(
            file=str(path),
            names=[e.name for e in aln],
            nleafs=len(aln),
        )
        node_score(node, aln, childs2, tree_matrix_file, data_map_file, cwd=cwd)

        if evaluate:  # evalNode is dead code for this pipeline
            raise NotImplementedError("evaluate=1 (evalNode) is not ported")
        node.class_ = list(node.names)
        node.qual = "0.0"
        node.qual_abs = "0.0"

        subtrees.append(node)
    return subtrees


def get_node_info(node: SubtreeNode, cluster_id: str, rank: int) -> str:
    """Port of ``getNodeInfo`` — one ``bestSubtrees`` line."""
    parts: list[str] = []
    parts.append(f"cent {cluster_id} rank {rank}")
    parts.append(f" score {node.score:.3f}")
    parts.append(f" cent {node.centerc}")
    parts.append(f" SVM {node.svm}")
    parts.append(" class " + ":".join(node.class_))
    parts.append(" names " + ":".join(node.names))
    parts.append(f" sci {node.sci:.2f}")
    parts.append(f" MPI {_perl_scalar(node.mpi)}")
    parts.append(" REL " + ":".join(str(r) for r in node.rel))
    parts.append(f" mfe {_perl_scalar(node.mfe)}")
    parts.append(f" dens {node.density}")
    parts.append(f" BSum {node.branchsum}")
    parts.append(f" nodeID {node.nodeid}")
    parts.append(f" nleafs {node.nleafs}")

    # perl quirk: $1 of the last successful FILE regex
    file_field = ""
    for rx in _FILE_FIELD_RES:
        m = rx.search(node.file)
        if m:
            file_field = m.group(1)
            break
    parts.append(f" file {file_field}")

    parts.append(" RNAZ " + ":".join(node.rnaz))
    parts.append(f" LEN_MEAN {node.len_mean}")
    parts.append(f" LEN_SD {node.len_sd}")
    parts.append(f" LEN_ALN {node.len_aln}")
    parts.append(f" QUAL {node.qual}")
    parts.append(f" QUAL_ABS {node.qual_abs}")
    parts.append(f" SC_SIMPLE {node.score_simple:.2f}")
    parts.append(f" OL {node.overlap}")
    parts.append(f" GL {node.gl_hit}")
    parts.append(f" LOC {float(node.score_loc):.2f}")
    parts.append(f" COV_EI {node.cov_ei:.2f}")
    parts.append(f" SIZE_BAL {node.size_bal:.2f}")
    return "".join(parts)


# ---------------------------------------------------------------------------
# mlocarna runs (port of computeTreeAligsLocP / mlocarna_center)
# ---------------------------------------------------------------------------


def _first_line(path: str | Path) -> str:
    with open(path) as fh:
        return fh.readline().rstrip("\n")


def _run_mlocarna(
    cmd: list[str], cwd: Path, log_prefix: Path | None
) -> None:
    """Run mlocarna, capturing stdout/stderr into ``{log_prefix}.locarna_call{,_err}``."""
    result = run_cmd(cmd, cwd=cwd, capture=True, check=False)
    if log_prefix is not None:
        ensure_dir(log_prefix.parent)
        Path(str(log_prefix) + ".locarna_call").write_text(result.stdout)
        Path(str(log_prefix) + ".locarna_call_err").write_text(result.stderr)
    if result.returncode != 0:
        log.warning(
            "mlocarna exited with %s (see %s)", result.returncode, log_prefix
        )


def compute_tree_aligs_locp(
    tgt_dir: str | Path,
    fa_tree_file: str | Path,
    tree_file: str | Path,
    min_seqs: int,
    max_seqs: int,
    maligs_opts: Sequence[str],
    dp_dir: str | Path,
    res_dir: str | Path,
    cwd: str | Path,
    jobs: int = 1,
    use_sim_tree: bool = False,
    use_probabilistic: bool = False,
) -> None:
    """Port of ``computeTreeAligsLocP`` — LocARNA alignment of every maximal
    subtree, harvesting pairwise intermediates into ``res_dir``.

    ``use_sim_tree``/``use_probabilistic`` are fixed to ``False`` by the
    original configuration; the ``--treefile``/``--probabilistic`` variants
    and the ``imMap`` bookkeeping they need are not ported.
    """
    tgt_dir = Path(tgt_dir)
    res_dir = Path(res_dir)
    dp_dir = Path(dp_dir)
    cwd = Path(cwd)

    # the original resolves all paths relative to its own working directory
    # (the tool's job dir == ``cwd``); do the same for relative arguments
    if not tgt_dir.is_absolute():
        tgt_dir = cwd / tgt_dir
    if not res_dir.is_absolute():
        res_dir = cwd / res_dir
    if not dp_dir.is_absolute():
        dp_dir = cwd / dp_dir
    fa_tree_file = Path(fa_tree_file)
    tree_file = Path(tree_file)
    if not fa_tree_file.is_absolute():
        fa_tree_file = cwd / fa_tree_file
    if not tree_file.is_absolute():
        tree_file = cwd / tree_file

    ensure_dir(tgt_dir)
    tree_str = _first_line(tree_file)
    tree = newick_tree_to_postorder2(tree_str)
    _childs2, _nodes2 = get_node_leafs(tree, 0)
    subtrees_href = get_subtrees(tree, min_seqs, max_seqs)

    ensure_dir(tgt_dir / "log")
    ensure_dir(res_dir)

    if use_sim_tree:
        raise NotImplementedError("use_sim_tree=1 (imMap/--treefile) is not ported")

    fa_tree = load_fasta_tables(fa_tree_file)

    # maximal subtrees only (value == key), numeric id order
    task_ids = [i for i in sorted(subtrees_href) if subtrees_href[i] == i]

    def run_one(sub_id: int) -> None:
        subtree_dir = tgt_dir / str(sub_id)
        ensure_dir(subtree_dir)

        childs, _nodes = get_node_leafs(tree, sub_id)
        write_subset_fasta(fa_tree, childs, subtree_dir / f"{sub_id}.fa", info=True)

        # dot-plot reuse: dead path (dp/ is never populated — see module doc);
        # the input/ dir is still created like the original
        if not use_probabilistic:
            input_dir = ensure_dir(subtree_dir / "input")
            for key in childs:
                dp_file = dp_dir / key
                if dp_file.exists():
                    target = input_dir / key
                    if target.exists() or target.is_symlink():
                        target.unlink()
                    os.link(dp_file, target)  # ln -f

        # --- mlocarna run (resumable: skip when result.aln exists) --------
        result_aln = subtree_dir / "results" / "result.aln"
        if not result_aln.exists():
            cmd = (
                ["mlocarna", "--tgtdir", f"{tgt_dir}/{sub_id}"]
                + list(maligs_opts)
                + ["--verbose", f"{tgt_dir}/{sub_id}/{sub_id}.fa"]
            )
            _run_mlocarna(
                cmd, cwd=cwd, log_prefix=tgt_dir / "log" / str(sub_id)
            )

        log.info("eval subtree %s from simtree", sub_id)
        eval_tree_str = _first_line(subtree_dir / "results" / "result.tree")
        eval_tree = newick_tree_to_postorder2(eval_tree_str)
        _leafs_subtree, nodes_subtree = get_node_leafs(eval_tree, 0)

        # --- harvest intermediates (postorder internal nodes) --------------
        # LocARNA 2.0.1 numbers intermediates/intermediate{N}.aln by internal
        # node label (creation order), NOT by postorder rank as the original
        # (written for LocARNA 1.8.10) assumed — probe-verified on all four
        # test subtrees.  Match every in-range node to the intermediate whose
        # alignment names equal the node's leafs (distinct clades => unique
        # match); the harvested file keeps the original's postorder name
        # intermediate_{sub_id}_{iidx}.aln.
        im_by_leafs: dict[frozenset[str], int] = {}
        for im_path in sorted(
            (subtree_dir / "intermediates").glob("intermediate*.aln")
        ):
            m = re.fullmatch(r"intermediate(\d+)\.aln", im_path.name)
            if not m:
                continue
            try:
                _, im_names, _ = read_clustalw_alignment(im_path.read_text())
            except OSError as exc:
                log.warning("cannot read intermediate %s: %s", im_path, exc)
                continue
            im_by_leafs[frozenset(im_names)] = int(m.group(1))

        iidx = 0
        for node_id in nodes_subtree:
            node = eval_tree[node_id]
            if node.leaf:
                continue
            iidx += 1
            if not (min_seqs <= node.nleafs <= max_seqs):
                continue

            node_childs, _ = get_node_leafs(eval_tree, node_id)
            im_idx = im_by_leafs.get(frozenset(node_childs))
            if im_idx is None:
                # the original's failing cp left no .aln behind and the node
                # was silently absent from the ranking — do the same
                log.warning(
                    "no mlocarna intermediate for clade %s of subtree %s "
                    "(skipped)",
                    ":".join(node_childs),
                    sub_id,
                )
                continue

            im_filename = f"intermediate_{sub_id}_{iidx}.aln"
            shutil.copy(
                subtree_dir / "intermediates" / f"intermediate{im_idx}.aln",
                res_dir / im_filename,
            )

            # parent leafs for the matrix file — STRING-sorted, like perl's
            # plain sort @{$childs}
            (res_dir / f"{im_filename}.subtree_ids").write_text(
                " ".join(sorted(childs)) + "\n"
            )

            result_matrix = subtree_dir / "results" / "result.matrix"
            if result_matrix.exists():
                shutil.copy(result_matrix, res_dir / f"{im_filename}.matrix")

            # --- RNAalifold consensus structure ----------------------------
            tmp_dir = Path(
                tempfile.mkdtemp(prefix="alifold_", dir=str(tgt_dir))
            )
            aln_abs = (
                subtree_dir / "intermediates" / f"intermediate{im_idx}.aln"
            ).resolve()
            alifold = run_cmd(
                [
                    "RNAalifold",
                    "-r",
                    "--noLP",
                    "--color",
                    "--aln",
                    str(aln_abs),
                ],
                cwd=tmp_dir,
                capture=True,
                check=False,  # 2>/dev/null in the original
            )
            call_lines = alifold.stdout.splitlines()
            line0 = (call_lines[0] + "\n") if call_lines else ""
            line1 = call_lines[1] if len(call_lines) > 1 else ""
            struct_m = _STRUCT_RE.match(line1.rstrip("\n"))
            cons_struct = struct_m.group(1) if struct_m else ""
            cons_rest = struct_m.group(2) if struct_m else ""

            alifold_out = res_dir / f"{im_filename}.alifold"
            with open(alifold_out, "w") as fh:
                fh.write(line0)
                fh.write(cons_struct + "\n")
                fh.write(cons_rest)  # no trailing newline, like the original

            for src, dst in (
                ("alirna.ps", res_dir / f"{im_filename}.alirna.ps"),
                ("aln.ps", res_dir / f"{im_filename}.ps"),
            ):
                src_path = tmp_dir / src
                if src_path.exists():
                    shutil.move(str(src_path), str(dst))

            shutil.rmtree(tmp_dir, ignore_errors=True)

    if jobs > 1 and len(task_ids) > 1:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(run_one, task_ids))
    else:
        for sub_id in task_ids:
            run_one(sub_id)


def mlocarna_center(
    fasta: str | Path,
    dir_: str | Path,
    dp_dir: str | Path,
    use_loc_p: bool,
    model_opts: Sequence[str],
    cwd: str | Path,
) -> None:
    """Port of ``mlocarna_center`` — model realignment.

    ``use_loc_p=1`` (the pipeline's only case) skips the dot-plot links.
    stdout+stderr of mlocarna go to ``{dir}/locarna.out`` (``> ... 2>&1``;
    the port concatenates the captured streams — the original interleaves
    them by write order, which only affects this log file).
    """
    dir_ = Path(dir_)
    dp_dir = Path(dp_dir)
    ensure_dir(dir_ / "input")

    fa = load_fasta_tables(fasta)
    if not use_loc_p:
        for key in fa.order:
            dp_file = dp_dir / key
            if dp_file.exists():
                target = dir_ / "input" / key
                if target.exists() or target.is_symlink():
                    target.unlink()
                target.symlink_to(dp_file)  # ln -f -s

    # NOTE: the original passes --skip-pp, but LocARNA 2.0.1's --skip-pp path
    # spawns `locarna` worker subprocesses with tgtdir-relative input paths
    # ("input/<seq>") that cannot be resolved from any cwd and die with exit
    # 255 (probe-verified; fails identically with cwd == tgtdir).  Since no
    # pair probs pre-exist in this pipeline, dropping the flag computes
    # exactly the same pair probs inline — same result.
    cmd = (
        ["mlocarna"]
        + list(model_opts)
        + ["--verbose", "--tgtdir", str(dir_), str(fasta)]
    )
    result = run_cmd(cmd, cwd=cwd, capture=True, check=False)
    (dir_ / "locarna.out").write_text(result.stdout + result.stderr)
    if result.returncode != 0:
        log.warning("mlocarna (model) exited with %s", result.returncode)


# ---------------------------------------------------------------------------
# stage entry point
# ---------------------------------------------------------------------------


def run_locarna_best_subtree(
    center_fa: str | Path,
    tree_file: str | Path,
    tree_matrix: str | Path,
    data_map: str | Path,
    workdir: str | Path,
    *,
    allow_overlap: bool = False,
    free_endgaps: str = "0",
    p: str = "0.001",
    max_diff_am: str = "50",
    max_diff: str = "100",
    tau: str = "50",
    plfold_minlen: str = "210",
    struct_weight: str = "180",
    indel_opening: str = "-400",
    indel: str = "-200",
    alifold_consensus_dp: str = "--alifold-consensus-dp",
    plfold_span: str = "300",
    plfold_winsize: str = "150",
    jobs: int = 1,
    force: bool = False,
) -> Path | None:
    """Port of the main body of ``locARNAGraphClust.pl``.

    Parameters mirror the tool's ARGV (``center_fa tree tree_matrix data_map
    allow_overlap free_endgaps p max_diff_am max_diff tau plfold_minlen
    struct_weight indel_opening indel alifold_consensus_dp plfold_span
    plfold_winsize``); everything is written below ``workdir``
    (``maligs.loc_new/``, ``SUBTREES/``, ``MODEL/``, ``Tree/``,
    ``bestSubtrees``).

    ``allow_overlap`` carries the Galaxy tool's inverted semantics — it is
    used directly as ``skip_overlap``: overlapping subtrees are dropped from
    model building only when truthy.

    Returns the path of ``MODEL/best_subtree.aln`` (the cmfinder input), or
    ``None`` when no subtree met the model criteria (the original then prints
    "No subtree/cluster ..." and exits 0).  ``plfold_span``/``plfold_winsize``
    only affect the dead ``use_prob_alig`` option strings and are unused.

    Resume: when ``MODEL/best_subtree.aln`` and ``MODEL/results/result.aln``
    already exist the stage is skipped entirely (pass ``force=True`` to redo).
    The per-subtree mlocarna runs inside are resumable independently via
    ``maligs.loc_new/<sub_id>/results/result.aln``.
    """
    workdir = Path(workdir)
    ensure_dir(workdir)

    # --- resume: completed model alignment short-circuits the stage --------
    # MODEL/best_subtree.aln is written before the center mlocarna run, and
    # MODEL/results/result.aln after it; both present means the whole stage
    # (subtree alignment, ranking, model) finished in a prior run.
    model_dir = workdir / "MODEL"
    best_aln = model_dir / "best_subtree.aln"
    if (
        not force
        and best_aln.exists() and best_aln.stat().st_size > 0
        and (model_dir / "results" / "result.aln").exists()
    ):
        log.info("LocARNA: MODEL outputs complete in %s — skipping "
                 "(use force to redo)", workdir)
        return best_aln

    # resolve relative inputs against the workdir (the original's cwd)
    def _resolve(p: str | Path) -> Path:
        p = Path(p)
        return p if p.is_absolute() else workdir / p

    center_fa = _resolve(center_fa)
    tree_file = _resolve(tree_file)
    tree_matrix = _resolve(tree_matrix)
    data_map = _resolve(data_map)

    # perl: free_endgaps "0" -> "" (empty flag)
    feg = "" if free_endgaps == "0" else free_endgaps
    acdp = alifold_consensus_dp

    # option lists (the original builds shell strings; empty flags collapse)
    base = ["-p", p, "--max-diff-am", max_diff_am, "--tau", tau, "--max-diff", max_diff]
    maligs_opts = base + ([acdp] if acdp else []) + ([feg] if feg else [])
    model_opts = (
        base
        + ([acdp] if acdp else [])
        + [
            "--indel-open",
            indel_opening,
            "--indel",
            indel,
            "--struct-weight",
            struct_weight,
        ]
        + ([feg] if feg else [])
    )
    # paligs/p_model options (OPTS_locarna_paligs / OPTS_locarna_p_model) are
    # dead unless use_prob_alig=1 — not ported.  plfold_span/plfold_winsize
    # only appear there.

    skip_overlap = bool(allow_overlap)

    # foldFasta.pl / dp/ dot plots: skipped (see module docstring)
    # plfold_minlen is only used by foldFasta.pl

    tree_str = _first_line(tree_file)

    compute_tree_aligs_locp(
        "maligs.loc_new",
        center_fa,
        tree_file,
        MIN_SEQS,
        MAX_SEQS,
        maligs_opts,
        "dp",
        "SUBTREES",
        cwd=workdir,
        jobs=jobs,
    )

    ensure_dir(workdir / "Tree")  # mkdir Tree (unused by the original)

    subtrees = rank_subtrees(
        workdir / "SUBTREES", tree_str, tree_matrix, data_map, cwd=workdir
    )

    # --- ranking / selection ----------------------------------------------
    best_subtrees_file = workdir / "bestSubtrees"
    subtrees_final: list[SubtreeNode] = []
    lines: list[str] = []
    for rank, t in enumerate(
        sorted(subtrees, key=lambda s: s.score_simple, reverse=True), start=1
    ):
        lines.append(get_node_info(t, CLUSTER_ID, rank) + "\n")
        if t.overlap and skip_overlap:
            continue
        # skip-unstable check is dead (skip_unstable=0)
        subtrees_final.append(t)

    best_subtrees_file.write_text("".join(lines))
    make_col_text = make_col(best_subtrees_file.read_text())
    best_subtrees_file.write_text(make_col_text)

    if not subtrees_final:
        log.warning(
            "\nNo subtree/cluster with model criteria found in tree! "
            "No model will be build. Exit...\n\n"
        )
        return None

    log.info(
        "Found %s models. Build model alignment now for best subtree... ",
        len(subtrees_final),
    )
    model_dir = ensure_dir(workdir / "MODEL")

    fa_center = load_fasta_tables(center_fa)
    subset_fa = model_dir / "model.tree.fa"
    write_subset_fasta(fa_center, subtrees_final[0].names, subset_fa, info=True)

    best_aln = Path(subtrees_final[0].file)
    shutil.copy(best_aln, model_dir / "best_subtree.aln")
    ps_file = Path(str(best_aln) + ".ps")
    if ps_file.exists():  # cp fails silently in the original
        shutil.copy(ps_file, model_dir / "best_subtree.aln.ps")

    # center_model_type == 5, center_tree_aligs == 1 != 2: realign the best
    # subtree with LocARNA (--skip-pp), unless a model result already exists
    if not (model_dir / "results" / "result.aln").exists():
        mlocarna_center(
            subset_fa, model_dir, "dp", True, model_opts, cwd=workdir
        )

    return model_dir / "best_subtree.aln"