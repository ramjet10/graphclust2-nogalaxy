"""Smoke test: cross-check graphclust2.stages.locarna against the real perl.

- extracts newick_tree_to_postorder2/getNodeLeafs/getSubtrees and
  read_clustalw_alnloh/read_clustalw_alignment VERBATIM from
  locARNAGraphClust.pl into a perl harness and compares tree parsing
- runs the real scoreAln.pl (with a Math::Round stub) against the ported
  score_aln_mpi
"""

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PL = ROOT / "reference/GraphClust-1/galaxy_wrappers/LocARNAGraphClust/locARNAGraphClust.pl"
SCORE = ROOT / "reference/GraphClust-1/galaxy_wrappers/LocARNAGraphClust/scoreAln.pl"
DATA = ROOT / "reference/galaxytools/tools/GraphClust/LocARNAGraphClust/test-data"
STUB = Path("/tmp/opencode/perlstub")

sys.path.insert(0, str(ROOT / "src"))
from graphclust2.stages.locarna import (  # noqa: E402
    get_node_leafs,
    get_subtrees,
    newick_tree_to_postorder2,
    read_clustalw_alnloh,
    score_aln_mpi,
)


def extract(lines: list[str], start: int, end: int) -> str:
    """1-based inclusive line range, verbatim."""
    return "\n".join(lines[start - 1 : end])


def build_harness() -> Path:
    lines = PL.read_text().splitlines()
    harness = f"""#!/usr/bin/env perl
use strict;
use warnings;
our $node_sym = '$$nodesym';

# ---- verbatim from locARNAGraphClust.pl L498-672 ----
{extract(lines, 498, 672)}
# ---- verbatim from locARNAGraphClust.pl L777-799 ----
{extract(lines, 777, 799)}
# ---- verbatim from locARNAGraphClust.pl L844-874 ----
{extract(lines, 844, 874)}
# ---- end verbatim ----

my $tree_file = $ARGV[0];
open(my $TREE, $tree_file) or die "cannot open $tree_file";
my $tree_str = <$TREE>;
close $TREE;
chomp $tree_str;

my ($nodes, $tree) = newick_tree_to_postorder2($tree_str);
my ($childs2, $nodes2) = getNodeLeafs($tree, 0);
my $used = getSubtrees($tree, 3, 7);

print "TOTALNODES ", scalar(keys %$tree), "\\n";
print "ROOTNODES ", scalar(@$nodes2), "\\n";
print "LEAFS_ROOT ", join(":", @$childs2), "\\n";
foreach my $id (sort {{ $a <=> $b }} keys %$used) {{
    next if ($used->{{$id}} != $id);
    my ($leafs, $ns) = getNodeLeafs($tree, $id);
    print "MAXSUB $id ", join(":", @$leafs), "\\n";
    print "SUBNODES $id ", join(":", @$ns), "\\n";
}}

# clustalw round-trip
my $aln = read_clustalw_alnloh($ARGV[1]);
foreach my $e (@$aln) {{
    print "ALN ", $e->{{name}}, " ", length($e->{{seq}}), "\\n";
}}
"""
    out = Path("/tmp/opencode/locarna_harness.pl")
    out.write_text(harness)
    return out


def main() -> None:
    tree_file = DATA / "1.1.tree"
    aln_file = DATA / "best_subtree.aln"

    # ---------------- perl harness ----------------
    harness = build_harness()
    res = subprocess.run(
        ["perl", str(harness), str(tree_file), str(aln_file)],
        capture_output=True,
        text=True,
        check=True,
    )
    perl: dict[str, list[str]] = {}
    for line in res.stdout.splitlines():
        key, _, rest = line.partition(" ")
        perl.setdefault(key, []).append(rest)

    # ---------------- python port ----------------
    tree_str = tree_file.read_text().splitlines()[0]
    tree = newick_tree_to_postorder2(tree_str)
    childs2, nodes2 = get_node_leafs(tree, 0)
    used = get_subtrees(tree, 3, 7)

    ok = True

    def cmp(label: str, a: object, b: object) -> None:
        nonlocal ok
        status = "OK " if a == b else "FAIL"
        if a != b:
            ok = False
        print(f"[{status}] {label}\n  perl: {a}\n  py  : {b}")

    cmp("TOTALNODES", int(perl["TOTALNODES"][0]), len(tree))
    cmp("ROOTNODES", int(perl["ROOTNODES"][0]), len(nodes2))
    cmp("LEAFS_ROOT", perl["LEAFS_ROOT"][0], ":".join(childs2))

    maximal_py = {i for i in used if used[i] == i}
    maximal_perl = [int(l.split(" ", 1)[0]) for l in perl["MAXSUB"] if l.split(" ", 1)[0].isdigit()]
    # MAXSUB lines carry "id leafs:..." — reparse ids from SUBNODES keys instead
    perl_max = sorted({int(l.split(" ")[0]) for l in perl["SUBNODES"]})
    cmp("MAXSUB ids", perl_max, sorted(maximal_py))

    for line in perl["MAXSUB"]:
        parts = line.split(" ", 1)
        sub_id = int(parts[0])
        leafs = parts[1].split(":")
        py_leafs, _ = get_node_leafs(tree, sub_id)
        cmp(f"MAXSUB {sub_id} leafs", leafs, py_leafs)

    for line in perl["SUBNODES"]:
        parts = line.split(" ", 1)
        sub_id = int(parts[0])
        nodes = [int(x) for x in parts[1].split(":")]
        _, py_nodes = get_node_leafs(tree, sub_id)
        cmp(f"MAXSUB {sub_id} nodes", nodes, py_nodes)

    # ---------------- clustalw reading ----------------
    aln_py = read_clustalw_alnloh(aln_file)
    cmp(
        "ALN names",
        [l.split(" ")[0] for l in perl["ALN"]],
        [e.name for e in aln_py],
    )
    cmp(
        "ALN seq lengths",
        [int(l.split(" ")[1]) for l in perl["ALN"]],
        [len(e.seq) for e in aln_py],
    )

    # ---------------- scoreAln.pl vs port ----------------
    STUB.mkdir(parents=True, exist_ok=True)
    (STUB / "Math").mkdir(exist_ok=True)
    (STUB / "Math" / "Round.pm").write_text(
        "package Math::Round;\nuse Exporter 'import';\n"
        "our @EXPORT_OK = qw(nearest);\n"
        "sub nearest { return $_[1] }\n1;\n"
    )
    res2 = subprocess.run(
        [
            "perl",
            str(SCORE),
            "-i",
            str(aln_file),
            "-f",
            "CLUSTALW",
            "-s",
            "mpi",
        ],
        capture_output=True,
        text=True,
        check=True,
        env={"PERL5LIB": str(STUB), "PATH": "/usr/bin:/bin"},
    )
    mpi_perl = res2.stdout.strip()
    mpi_py = score_aln_mpi(aln_file)
    cmp("scoreAln MPI", mpi_perl, mpi_py)

    print("\nALL OK" if ok else "\nFAILURES PRESENT")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()