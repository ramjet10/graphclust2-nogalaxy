"""RNAfold stage — MFE secondary-structure prediction (ViennaRNA).

Port of the workflow's RNAfold tool step (the ``viennarna_rnafold`` Galaxy
tool, ViennaRNA 2.2.10 in the shipped workflows; the binary used here is
2.6.4, which supports every option the tool exposes).  The stage consumes the
preprocessing ``data.fasta`` (fragment sequences) and writes ViennaRNA's
"simple" prediction format — ``>header`` / sequence / ``(((...))) (energy)`` —
which the structure-to-GSPAN stage consumes via
:func:`graphclust2.stages.gspan.read_vrna_fasta` (``inputFormat=
vrna-simple``, ``structureType=MFE`` in the workflow's tool_state).

Reference wiring: ``reference/GraphClust-2/workflows/GraphClust_main_1r.ga``
(step 2 "RNAfold", fed by Preprocessing's ``data.fasta`` output; its stdout
``dot_bracket_stdout`` feeds "Structure to GSPAN").  The tool_state carries
``temperature=37.0``, ``dangling=2``, ``mea=false``, ``pf=false`` and
advancedOptions ``noclosinggu/noconversion/nogu/nolp/nops/notetra=true``,
``nsp=""``, ``circular=false``, ``gquad=false``.

Fidelity notes
--------------
* **Flag mapping** (verified against ``RNAfold --full-help`` on 2.6.4):
  ``--noLP --noconv --noGU --noClosingGU --noTetra --noPS -T 37.0 -d 2``.
  ``--noDP`` is deliberately NOT passed — it requires ``-p`` (partition
  function), which ``pf=false`` disables (RNAfold rejects it otherwise).
* **stdin invocation**: the fragment FASTA is fed via stdin and the prediction
  is captured from stdout (like the RNAshapes stage's per-sequence calls).
  This also avoids RNAfold's habit of writing ``rna.ps``/``dot.ps`` next to
  a file-argument input; ``--noPS`` suppresses the postscript plot in any
  case.
* **MFE only**: no MEA, no partition function, no base-pair probabilities —
  the workflow's GSPAN step reads the single MFE structure per sequence
  (``read_vrna_fasta`` takes the first structure line as ``struct_mfe``).
* **Parallelism**: ``threads=N`` adds ViennaRNA's ``--jobs=N`` (batch input
  split across N threads); the output is verified identical to ``threads=1``.
  The pipeline sets it from the global ``--jobs``.
* Resume: an existing, non-empty output file short-circuits the stage
  (``force=True`` redoes it), matching the other stages' marker convention.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

from ..utils import ensure_dir, log

__all__ = ["RNAfoldParams", "run_rnafold"]


@dataclass
class RNAfoldParams:
    """RNAfold invocation parameters (workflow tool_state defaults)."""

    temperature: float = 37.0  # -T
    dangling: int = 2  # -d (dangling-end energies; workflow: 2)
    no_gu: bool = True  # --noGU
    no_closing_gu: bool = True  # --noClosingGU
    no_lp: bool = True  # --noLP (no lonely pairs)
    no_tetra: bool = True  # --noTetra (no loop-stacking energies)
    noconv: bool = True  # --noconv (no T->U substitution)
    no_ps: bool = True  # --noPS (no postscript plot)
    # --jobs=N: ViennaRNA's batch parallelism (splits the input into N jobs
    # folded on multiple threads; the prediction output is verified identical
    # to the serial run). 1 = serial (the workflow default).  The long
    # '--jobs=N' form is required — the short '-j' takes no separate value.
    # Note: this is NOT '-p' — that is the partition function, deliberately
    # unused here (see the fidelity notes above).
    threads: int = 1
    rnafold_bin: str = "RNAfold"


def build_rnafold_cmd(params: RNAfoldParams) -> list[str]:
    """The RNAfold command line (flags in a stable, readable order)."""
    cmd = [params.rnafold_bin]
    if params.no_lp:
        cmd.append("--noLP")
    if params.noconv:
        cmd.append("--noconv")
    if params.no_gu:
        cmd.append("--noGU")
    if params.no_closing_gu:
        cmd.append("--noClosingGU")
    if params.no_tetra:
        cmd.append("--noTetra")
    if params.no_ps:
        cmd.append("--noPS")
    cmd += ["-T", str(params.temperature), "-d", str(params.dangling)]
    if params.threads > 1:
        cmd += [f"--jobs={params.threads}"]
    return cmd


def run_rnafold(
    input_fasta: str | Path,
    out_file: str | Path,
    params: RNAfoldParams | None = None,
    *,
    force: bool = False,
) -> Path:
    """Predict MFE structures for every sequence in ``input_fasta``.

    Runs RNAfold on the FASTA (via stdin) and writes its ViennaRNA-simple
    stdout to ``out_file``; returns the output path.  An existing non-empty
    ``out_file`` skips the run unless ``force=True``.
    """
    params = params or RNAfoldParams()
    input_fasta = Path(input_fasta)
    out_file = Path(out_file)

    if out_file.exists() and out_file.stat().st_size > 0 and not force:
        log.info("RNAfold output %s exists — skipping (use force to redo)",
                 out_file)
        return out_file

    ensure_dir(out_file.parent)
    seqs = input_fasta.read_text()
    if not seqs.strip():
        raise RuntimeError(f"RNAfold input {input_fasta} is empty")

    cmd = build_rnafold_cmd(params)
    log.info("RNAfold: folding %s -> %s", input_fasta, out_file)
    proc = subprocess.run(
        cmd, input=seqs, capture_output=True, text=True, check=False
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"RNAfold failed ({proc.returncode}) on {input_fasta}\n"
            f"--- stderr ---\n{proc.stderr}"
        )
    if not proc.stdout.strip():
        raise RuntimeError(
            f"RNAfold produced no output for {input_fasta}"
        )

    out_file.write_text(proc.stdout)
    n_struct = sum(
        1 for line in proc.stdout.splitlines()
        if line and line[0] in ".()"
    )
    log.info("RNAfold: %d structures predicted", n_struct)
    return out_file