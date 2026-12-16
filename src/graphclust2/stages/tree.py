"""WPGMA tree building — port of ``pgma`` and ``rnaclustScores2Dist.pl``.

GraphClust builds a hierarchical tree over the k-nearest-neighbour fragments
of every candidate cluster.  The original pipeline (see
``reference/GraphClust-1/galaxy_wrappers/PrepareForMlocarna/newpreMlocarna.pl``,
``matrix2tree``) does this in three shell steps:

1. ``awk '{for(i=1;i<NR;i++){print NR,i,$(i)}}'`` — extract the strict lower
   triangle of the kNN×kNN similarity matrix as triples ``row col value``;
2. ``rnaclustScores2Dist.pl --quantile 1.0`` — convert similarities to
   distances ``d = max(m - s, 0)`` where ``m`` is the (quantile-selected)
   maximum similarity;
3. ``pgma names dist-list`` — weighted-PGMMA clustering, printing a newick
   tree with branch lengths.

This module ports all three steps to Python.  Numerical fidelity notes
(matter for byte-exact reproduction of the reference trees):

* the C++ ``pgma`` stores the distance matrix as 32-bit ``float`` and
  performs the cluster-update arithmetic in single precision, so this port
  uses ``numpy.float32`` throughout (heights/branch lengths are computed in
  double exactly like the C++ ``double`` variables);
* branch lengths are printed like ``std::cout`` with default formatting,
  i.e. ``%g`` with precision 6 (``0.133216``, ``0`` for zero);
* the distance list is parsed straight from its decimal text representation
  into ``float32`` (``np.float32(str)``), matching the C++ stream extraction
  into a ``float`` — this avoids double rounding.

Reference: ``reference/GraphClust-1/pgma_src/pgma{.cc,_aux.cc,_aux.hh}`` and
``reference/GraphClust-1/galaxy_wrappers/PrepareForMlocarna/
rnaclustScores2Dist.pl``.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from graphclust2.utils import log

# ---------------------------------------------------------------------------
# number formatting
# ---------------------------------------------------------------------------


def perl_num(x: float) -> str:
    """Stringify a number the way perl does.

    Perl prints integral values without a decimal point (``5`` instead of
    ``5.0``) and floats with up to 15 significant digits, trailing zeros
    stripped (``0.3`` for ``0.1 + 0.2``).
    """
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    if x == int(x) and abs(x) < 2**53:
        return str(int(x))
    return f"{x:.15g}"


def cpp_num(x: float) -> str:
    """Format a double like ``std::cout`` with default settings.

    C++ default float formatting is ``%g`` with precision 6: six significant
    digits, trailing zeros stripped, scientific notation for exponents < -4
    or >= 6.
    """
    return f"{x:.6g}"


# ---------------------------------------------------------------------------
# rnaclustScores2Dist.pl
# ---------------------------------------------------------------------------

# score-collection pass: ``$line =~ /^\S+\s+\S+\s+(\S+)\s+/`` — note the
# trailing ``\s+`` which matches the newline (perl ``\s`` includes ``\n``),
# so every complete line qualifies.
_SCORE_RE = re.compile(r"^(\S+)\s+(\S+)\s+(\S+)\s+")
# output pass: ``$line =~ /^(\S+\s+\S+)\s+(\S+)/``
_PAIR_RE = re.compile(r"^(\S+\s+\S+)\s+(\S+)")


def scores_to_dist(text: str, quantile: float = 0.9993) -> str:
    """Convert a list of ``i j score`` triples to ``i j distance`` triples.

    Port of ``rnaclustScores2Dist.pl``.  Lines whose score is ``inf`` are
    passed through unchanged (and excluded from the quantile computation —
    they indicate "no similarity" for local clustering).  The reference
    similarity ``m`` is ``sorted_scores[int(quantile * (n - 1))]`` (perl
    truncates the float array index towards zero); distances are
    ``max(m - score, 0)``.
    """
    lines = text.splitlines(keepends=True)

    scores: list[str] = []
    for line in lines:
        m = _SCORE_RE.match(line)
        if m and "inf" not in line:
            scores.append(m.group(3))

    m_value = 0.0
    if scores:
        sscores = sorted(float(s) for s in scores)
        m_value = sscores[int(quantile * (len(sscores) - 1))]
    else:
        # perl: $m is undef -> "$m - $2 > 0" is false for any sane score, so
        # every distance becomes 0
        log.warning("scores_to_dist: no valid scores found; using m = 0")

    out: list[str] = []
    for line in lines:
        m = _PAIR_RE.match(line)
        if m and "inf" not in line:
            val = m_value - float(m.group(2))
            num = perl_num(val) if val > 0 else "0"
            out.append(f"{m.group(1)} {num}\n")
        else:
            out.append(line)
    return "".join(out)


def scores_to_dist_file(
    in_path: str | Path, out_path: str | Path, quantile: float = 0.9993
) -> None:
    """File wrapper around :func:`scores_to_dist`."""
    text = Path(in_path).read_text()
    Path(out_path).write_text(scores_to_dist(text, quantile=quantile))


# ---------------------------------------------------------------------------
# pgma (WPGMA)
# ---------------------------------------------------------------------------


@dataclass
class _Node:
    """Port of ``Tree::Node`` in ``pgma_aux.hh``."""

    label: str = ""
    left: _Node | None = None
    right: _Node | None = None
    height: float = 0.0  # double
    length: float = 0.0  # double
    size: int = 1


def _node_to_newick(node: _Node) -> str:
    """Port of ``Tree::Node::print`` (newick ``label:length``)."""
    if node.left is None and node.right is None:
        s = node.label
    else:
        left = _node_to_newick(node.left) if node.left is not None else "()"
        right = _node_to_newick(node.right) if node.right is not None else "()"
        s = f"({left},{right})"
    return f"{s}:{cpp_num(node.length)}"


def parse_dist_list(text: str) -> list[tuple[int, int, np.float32]]:
    """Parse a pgma distance list (whitespace-separated ``i j d`` triples).

    Mirrors ``DistMatrix::read`` (``while (in >> i >> j >> dist)``); indices
    are 1-based.  ``dist`` is parsed directly into ``float32`` like the C++
    ``float`` stream extraction (``inf`` tokens become infinity).
    """
    tokens = text.split()
    if len(tokens) % 3 != 0:
        log.warning(
            "parse_dist_list: %d tokens is not a multiple of 3; "
            "trailing incomplete triple ignored",
            len(tokens),
        )
    triples: list[tuple[int, int, np.float32]] = []
    for k in range(0, len(tokens) - 2, 3):
        i, j = int(tokens[k]), int(tokens[k + 1])
        dist = np.float32(tokens[k + 2])
        triples.append((i, j, dist))
    return triples


def parse_names_file(path: str | Path) -> list[str]:
    """Read a pgma names file (whitespace-separated tokens, like
    ``Descriptions::read``)."""
    return Path(path).read_text().split()


def pgma(
    names: list[str],
    triples: list[tuple[int, int, object]],
    wpgma: bool = True,
) -> str:
    """Weighted-PGMMA clustering; returns the newick tree (trailing newline).

    Faithful port of ``Tree::pgma`` in ``pgma_aux.cc``:

    * the distance matrix is stored as ``float32`` (C++ ``float``), lower
      triangle only, indexed by the *original* cluster indices;
    * repeatedly merge the pair of clusters with minimal distance; the merge
      height is ``d/2``; branch lengths are ``height - child_height``;
    * the merged node becomes ``cluster[min_i]`` with ``left = cluster[min_i]``
      (the *larger* index) and ``right = cluster[min_j]``;
    * distances to the new cluster are updated size-weighted (WPGMA) in
      single precision;
    * the root branch length is set to 0.

    ``triples`` entries are ``(i, j, value)`` with 1-based indices and
    ``j <= i``; ``value`` may be a string, float or numpy scalar.
    """
    n = len(names)
    if n == 0:
        return "()\n"

    # DistMatrix: lower triangle, ref(i, j) requires j <= i
    d = np.zeros((n, n), dtype=np.float32)
    for i, j, dist in triples:
        i0, j0 = int(i) - 1, int(j) - 1
        if j0 > i0:
            raise ValueError(
                f"pgma: distance triple ({i},{j}) violates j <= i "
                "(expected lower-triangle order)"
            )
        d[i0, j0] = dist

    def ref_o(i: int, j: int) -> np.float32:
        return d[i, j] if j <= i else d[j, i]

    def set_ref_o(i: int, j: int, v: np.float32) -> None:
        if j <= i:
            d[i, j] = v
        else:
            d[j, i] = v

    cluster = [_Node(label=names[i]) for i in range(n)]
    cluster_idxs = list(range(n))
    ncluster = n

    while ncluster > 1:
        # search for the pair of clusters with minimal distance
        # (iteration order matters for tie-breaking: xi/xj ascending,
        # strict <, j < i)
        min_i = -1
        min_j = -1
        min_xj = -1
        min_d = 1.0e100
        for xi in range(ncluster):
            i = cluster_idxs[xi]
            for xj in range(ncluster):
                j = cluster_idxs[xj]
                if j < i and float(d[i, j]) < min_d:
                    min_d = float(d[i, j])
                    min_i = i
                    min_j = j
                    min_xj = xj

        # merge the two clusters min_i and min_j
        height = float(d[min_i, min_j]) / 2.0

        size_i = cluster[min_i].size
        size_j = cluster[min_j].size

        cluster[min_i].length = height - cluster[min_i].height
        cluster[min_j].length = height - cluster[min_j].height

        cluster[min_i] = _Node(
            left=cluster[min_i], right=cluster[min_j], height=height,
            size=size_i + size_j,
        )

        # remove cluster min_j (swap with the last active slot)
        ncluster -= 1
        cluster_idxs[min_xj] = cluster_idxs[ncluster]
        del cluster_idxs[ncluster]

        # compute new distances to the merged cluster (reuses row min_i);
        # single-precision arithmetic like the C++ float expression
        for xk in range(ncluster):
            k = cluster_idxs[xk]
            if k != min_i:
                a = ref_o(min_i, k)
                b = ref_o(min_j, k)
                if wpgma:
                    val = (
                        np.float32(size_i) * a + np.float32(size_j) * b
                    ) / np.float32(size_i + size_j)
                else:
                    # C++: (float + float) / 2.0 -> double -> stored as float
                    val = np.float32((float(a) + float(b)) / 2.0)
                set_ref_o(min_i, k, val)
        d[min_i, min_j] = np.float32(0.0)

    root = cluster[cluster_idxs[0]]
    root.length = 0.0
    return _node_to_newick(root) + "\n"


def pgma_file(names_path: str | Path, dist_path: str | Path, wpgma: bool = True) -> str:
    """``pgma names dist-list`` — read both files, return the newick tree."""
    names = parse_names_file(names_path)
    triples = parse_dist_list(Path(dist_path).read_text())
    return pgma(names, triples, wpgma=wpgma)


# ---------------------------------------------------------------------------
# matrix2tree (newpreMlocarna.pl)
# ---------------------------------------------------------------------------


def matrix_to_tree(matrix_text: str, names: list[str]) -> str:
    """Build a newick tree from a square similarity matrix.

    Port of ``matrix2tree`` in ``newpreMlocarna.pl``: extract the lower
    triangle as ``row col value`` triples (awk), convert to distances with
    ``rnaclustScores2Dist.pl --quantile 1.0`` and cluster with WPGMA.  The
    matrix rows/columns must correspond to ``names`` in order.
    """
    # awk '{for(i=1;i<NR;i++){print NR,i,$(i)}}'
    score_lines: list[str] = []
    for nr, row in enumerate(matrix_text.splitlines(), start=1):
        vals = row.split()
        if len(vals) < nr:
            raise ValueError(
                f"matrix row {nr} has {len(vals)} columns, expected >= {nr}"
            )
        for i in range(1, nr):
            score_lines.append(f"{nr} {i} {vals[i - 1]}")
    score_list = "".join(line + "\n" for line in score_lines)

    dist_list = scores_to_dist(score_list, quantile=1.0)
    triples = parse_dist_list(dist_list)
    return pgma(names, triples)


def matrix_to_tree_file(
    matrix_path: str | Path, names_path: str | Path, out_path: str | Path
) -> str:
    """File wrapper around :func:`matrix_to_tree`; writes the newick tree."""
    matrix_text = Path(matrix_path).read_text()
    names = parse_names_file(names_path)
    tree = matrix_to_tree(matrix_text, names)
    Path(out_path).write_text(tree)
    return tree