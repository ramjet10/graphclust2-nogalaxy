"""cmfinder consensus-motif refinement — port of ``cmFinder.py``.

For one candidate cluster this stage takes the LocARNA best-subtree alignment
(``MODEL/best_subtree.aln``, CLUSTALW) and the preMlocarna candidate FASTA and
produces the final motif alignment ``model.cmfinder.stk`` (Stockholm) that the
cmbuild stage consumes:

1. ``cp -f model_tree.stk model.cmfinder.stk``
2. **alifold.pl port** (``write_alifold_consensus``): ``RNAalifold -r --noLP
   --color --aln`` on the CLUSTALW alignment; the stdout consensus line, the
   bracket-only consensus structure and the energy remainder are written to
   ``<aln>.alifold`` (``alirna.ps``/``aln.ps`` are moved next to the input).
3. **mloc2stockholm.pl port, split_input=yes path** (``clustal_to_stockholm``):
   CLUSTALW rows + the ``.alifold`` structure line -> ``model.cmfinder.stk.sth``
   (Stockholm with a ``#=GC SS_cons`` row), renamed to ``model.tree.stk``.
4. ``cmfinder [--g V] -a model.tree.stk cmfinder.fa output`` — the alignment
   goes to **stdout** (captured into ``model.cmfinder.stk``); the ``output``
   file (an Infernal-0.7 CM) and ``latest.cm`` (identical content) are cmfinder
   byproducts.
5. ``output`` is deleted (the workflow builds its own CM with the newer
   ``cmbuild`` — cmfinder 0.2 bundles Infernal 0.7); if cmfinder did not write
   it, ``model.tree.stk`` is copied over ``model.cmfinder.stk`` as a fallback
   (cmFinder.py's ``copyfile`` branch).

Reference: ``reference/galaxytools/tools/GraphClust/CMFinder/cmFinder.py``
(Galaxy tool ``cmFinder``, which pins ``cmfinder 0.2`` and viennarna 2.2.10),
``reference/GraphClust-1/galaxy_wrappers/CMFinder/alifold.pl`` and the
``split_input=yes`` branch of ``reference/GraphClust-1/galaxy_wrappers/
LocARNAGraphClust/mloc2stockholm.pl``.

Fidelity notes
--------------
* **cmfinder version**: the plan originally pinned bioconda's 0.4.1.9, but that
  release prints *nothing* to stdout (probe-verified) and its EM behaviour
  differs (a sequence dropped, weights changed); the Galaxy tool XML pins
  ``cmfinder 0.2``, whose stdout alignment reproduces the tool's test-data
  byte-for-byte (md5-verified, deterministic, input-row-order independent).
* **alifold.pl's ``var/tmp/alifold_$$`` dance is replaced** by a unique
  ``tempfile.mkdtemp`` scratch directory with absolute paths.  The original only
  works because a fresh Galaxy job dir has no ``var/`` — its ``mkdir`` fails
  silently, the ``chdir`` fails, and RNAalifold runs in the job dir; if
  ``var/tmp`` *does* exist, RNAalifold cannot resolve the relative alignment
  path, the ``.alifold`` comes out empty and mloc2stockholm dies with rc=2
  (probe-verified, case d).  The port is cwd-independent and reproduces the
  observable case-a artifacts.
* **mloc2stockholm's perl ``%elements`` hash order is nondeterministic** across
  runs (SIPHash randomisation, probe-verified: two identical runs emitted
  different row orders).  The port emits rows in CLUSTALW first-appearance
  order; cmfinder 0.2's output is provably independent of the input row order
  (probe-verified: identical md5 from a permuted ``model.tree.stk``).
* perl's ``\\w`` is ASCII-only; the ported regexes use ``re.ASCII``.
* ``RNAalifold``'s stderr is discarded (the original's ``2>/dev/null``);
  cmfinder's stdout is captured to ``model.cmfinder.stk`` and its stderr is
  logged only on failure (the original inherits both).
* ``--g``/value travel together (cmFinder.py reads argv[4]/argv[5] only when
  both exist); omitting them lets cmfinder use its own default gap threshold
  (probe-verified: different from ``--g 1.0`` output).
* the ``split_input=no``, ``interval_only``/``rel_signal``/``mode`` branches of
  mloc2stockholm.pl and alifold.pl's usage/help paths are dead code for this
  pipeline and not ported.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from pathlib import Path

from ..utils import ensure_dir, log, run_cmd

__all__ = [
    "SS_CONS_LABEL",
    "clustal_to_stockholm",
    "write_alifold_consensus",
    "run_cmfinder",
]

SS_CONS_LABEL = "#=GC SS_cons"

# perl: /([\(\).]*)(.*)/ — leading bracket run, remainder (energy text)
_STRUCT_RE = re.compile(r"([\(\).]*)(.*)")
# perl: /CLUSTAL.*/  (unanchored, banner lines are skipped)
_CLUSTAL_BANNER_RE = re.compile(r"CLUSTAL.*", re.ASCII)
# perl: /([\w]+[\W]+[\w\-\~]+)$/  (name <ws> sequence rows; $-anchored)
_CLUSTAL_ROW_RE = re.compile(r"([\w]+[\W]+[\w\-\~]+)$", re.ASCII)


# ---------------------------------------------------------------------------
# mloc2stockholm.pl port (split_input=yes path)
# ---------------------------------------------------------------------------


def clustal_to_stockholm(clustal_text: str, con_struct_text: str) -> str:
    """Port of ``mloc2stockholm.pl -file CLUSTAL -split_input yes
    --con_struct STRUCT`` — returns the ``<file>.sth`` content.

    The consensus structure is line 2 of ``con_struct_text`` with ``(``->``<``,
    ``)``->``>`` and ``-``->``.``, truncated at the first whitespace run (perl's
    ``s/\\s+.*$//g``).  CLUSTALW rows matching ``name <ws> seq`` are accumulated
    per name (``~`` becomes ``-``); the name field of every row is padded to
    ``max(max name length, len("#=GC SS_cons")) + 10`` columns.

    Row order is CLUSTALW first-appearance order; the original iterates a perl
    hash (nondeterministic order — see module docstring).
    """
    # --- consensus structure (line 2 of the con_struct file) --------------
    structure = ""
    con_lines = con_struct_text.split("\n")
    if len(con_lines) > 1:  # perl: $line_counter == 2
        line = con_lines[1]  # chomp (split("\n") already removed the "\n")
        line = line.replace("(", "<").replace(")", ">").replace("-", ".")
        # perl: $structure =~ s/\s+.*$//g  (cut at the first whitespace run)
        structure = re.sub(r"\s+.*$", "", line)

    # --- CLUSTALW rows ------------------------------------------------------
    elements: dict[str, str] = {}
    for raw in clustal_text.split("\n"):
        if _CLUSTAL_BANNER_RE.search(raw):
            continue
        if _CLUSTAL_ROW_RE.search(raw):
            fields = raw.split()
            # perl would operate on an undef $line[1] here (warning, value
            # stays undef -> prints as ""); unreachable for real CLUSTALW
            name = fields[0]
            seq = fields[1].replace("~", "-") if len(fields) > 1 else ""
            elements[name] = elements.get(name, "") + seq

    # --- padding + emission --------------------------------------------------
    heads = list(elements.keys())
    max_head_len = 0
    for key in heads:
        if len(key) > max_head_len:
            max_head_len = len(key)
    if len(SS_CONS_LABEL) > max_head_len:
        max_head_len = len(SS_CONS_LABEL)
    max_head_len += 10

    parts: list[str] = ["# STOCKHOLM 1.0\n\n"]
    for k in heads:
        parts.append(k + " " * (max_head_len - len(k)) + elements[k] + "\n")
    # $blank is 0 on this path -> the blankline is not extended by the while
    # loop; it is padded straight to max_head_len below
    parts.append(
        SS_CONS_LABEL + " " * (max_head_len - len(SS_CONS_LABEL)) + structure + "\n"
    )
    parts.append("//")  # no trailing newline, like the original
    return "".join(parts)


# ---------------------------------------------------------------------------
# alifold.pl port
# ---------------------------------------------------------------------------


def write_alifold_consensus(
    aln_path: str | Path,
    out_dir: str | Path,
    *,
    rnadalifold_bin: str = "RNAalifold",
) -> Path:
    """Port of ``alifold.pl -file ALN`` — writes ``<aln>.alifold``.

    Runs ``RNAalifold -r --noLP --color --aln`` on the (absolute) alignment
    path in a unique scratch directory; stdout line 0 (consensus sequence), the
    bracket-only consensus structure (line 1 up to the first non-bracket) and
    the remainder (energy text) become the three lines of ``.alifold`` (the
    last line has no trailing newline).  ``alirna.ps``/``aln.ps`` are moved to
    ``<aln>.alirna.ps``/``<aln>.ps`` when RNAalifold wrote them.
    """
    aln_path = Path(aln_path)
    out_dir = Path(out_dir)
    ensure_dir(out_dir)

    tmp_dir = Path(tempfile.mkdtemp(prefix="alifold_", dir=str(out_dir)))
    try:
        result = run_cmd(
            [rnadalifold_bin, "-r", "--noLP", "--color", "--aln", str(aln_path)],
            cwd=tmp_dir,
            capture=True,
            check=False,  # the original redirects stderr to /dev/null
        )
        call_lines = result.stdout.splitlines()
        line0 = (call_lines[0] + "\n") if call_lines else ""
        line1 = call_lines[1] if len(call_lines) > 1 else ""
        m = _STRUCT_RE.match(line1.rstrip("\n"))
        cons_struct = m.group(1) if m else ""
        cons_rest = m.group(2) if m else ""

        out_alifold = out_dir / (aln_path.name + ".alifold")
        with open(out_alifold, "w") as fh:
            fh.write(line0)
            fh.write(cons_struct + "\n")
            fh.write(cons_rest)

        for src, suffix in (("alirna.ps", ".alirna.ps"), ("aln.ps", ".ps")):
            src_path = tmp_dir / src
            if src_path.exists():
                shutil.move(str(src_path), str(out_dir / (aln_path.name + suffix)))
        return out_alifold
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# stage entry point
# ---------------------------------------------------------------------------


def run_cmfinder(
    model_tree_stk: str | Path,
    cmfinder_fa: str | Path,
    workdir: str | Path,
    *,
    gap_flag: str | None = None,
    gap_value: str | None = None,
    cmfinder_bin: str = "cmfinder",
    rnadalifold_bin: str = "RNAalifold",
    force: bool = False,
) -> Path:
    """Port of the main body of ``cmFinder.py``.

    Parameters mirror the tool's ARGV (``model_tree_stk cmfinder_fa path
    [gapCmd gapVal]``); the ``path`` argument (the wrappers' directory) is
    obsolete — the ported helpers are in-process.  ``gap_flag``/``gap_value``
    are ``"--g"`` and e.g. ``"1.0"`` (both or neither; the Galaxy tool's
    conditional selector defaults to ``--g 1.0``).

    Everything is written below ``workdir`` (``model.cmfinder.stk``,
    ``model.tree.stk``, ``model_tree.stk.alifold``, ``latest.cm``).  Returns
    the path of ``model.cmfinder.stk`` — the Stockholm alignment consumed by
    the cmbuild stage.

    Resumability: with ``force=False`` an existing non-empty ``model.cmfinder.stk``
    short-circuits the stage (same staleness caveat as the other stages'
    output-existence guards).
    """
    workdir = Path(workdir)
    ensure_dir(workdir)

    # resolve relative inputs against the workdir (the original's cwd)
    def _resolve(p: str | Path) -> Path:
        p = Path(p)
        return p if p.is_absolute() else workdir / p

    model_tree_stk = _resolve(model_tree_stk)
    cmfinder_fa = _resolve(cmfinder_fa)

    if (gap_flag is None) != (gap_value is None):
        raise ValueError(
            "gap_flag and gap_value must be given together "
            "(cmFinder.py reads both argv[4] and argv[5] or neither)"
        )

    cmfinder_stk = workdir / "model.cmfinder.stk"
    if cmfinder_stk.exists() and cmfinder_stk.stat().st_size > 0 and not force:
        log.info("cmfinder: %s exists — skipping (use force=True to redo)", cmfinder_stk)
        return cmfinder_stk

    # 1. cp -f model_tree.stk model.cmfinder.stk
    shutil.copy(model_tree_stk, cmfinder_stk)

    # 2. alifold.pl -> <model_tree_stk>.alifold (consensus structure source)
    alifold_file = write_alifold_consensus(
        model_tree_stk, workdir, rnadalifold_bin=rnadalifold_bin
    )

    # 3. mloc2stockholm.pl -split_input yes -> model.cmfinder.stk.sth
    #    (renamed to model.tree.stk, like the original's mv)
    stockholm = clustal_to_stockholm(
        cmfinder_stk.read_text(), alifold_file.read_text()
    )
    sth = workdir / "model.cmfinder.stk.sth"
    sth.write_text(stockholm)
    model_tree_stk_out = workdir / "model.tree.stk"
    os.replace(sth, model_tree_stk_out)

    # 4. cmfinder [--g V] -a model.tree.stk cmfinder.fa output
    #    (stdout = the final alignment; "output"/"latest.cm" land in workdir)
    cmd = [cmfinder_bin]
    if gap_flag is not None:
        cmd += [gap_flag, gap_value]
    cmd += ["-a", str(model_tree_stk_out), str(cmfinder_fa), "output"]
    result = run_cmd(cmd, cwd=workdir, capture=True, check=False)
    cmfinder_stk.write_text(result.stdout)
    if result.returncode != 0:
        log.warning(
            "cmfinder exited with %s: %s",
            result.returncode,
            result.stderr.strip()[:500],
        )
    if not result.stdout:
        # e.g. cmfinder >= 0.3 writes nothing to stdout — the fallback below
        # would silently mask that; make it visible
        log.warning("cmfinder produced an empty alignment on stdout")

    # 5. rm the CM byproduct (the workflow rebuilds the CM with cmbuild);
    #    without it, fall back to the initial alignment (cmFinder.py's copyfile)
    if (workdir / "output").exists():
        (workdir / "output").unlink()
    else:
        log.warning(
            "cmfinder produced no 'output' CM — copying model.tree.stk "
            "over model.cmfinder.stk (cmFinder.py fallback)"
        )
        shutil.copy(model_tree_stk_out, cmfinder_stk)

    return cmfinder_stk