"""Infernal stage: covariance-model build, calibration and database scan.

For one candidate cluster this stage takes the cmfinder consensus alignment
(``model.cmfinder.stk``, Stockholm) and the preprocessing ``data.fasta.scan``
(full original sequences keyed ``SEQ<idx>``) and produces the calibrated
covariance model plus its cmsearch hit table — the inputs the collection stage
consumes:

1. **cmbuild** (workflow steps 9/16, ``infernal_cmbuild`` tool 1.1.2.0):
   ``cmbuild --fast --symfrac 0.5 --wpb --enone
   --p7ere 0.38 --EmN 200 --EvN 200 --ElfN 200 --EgfN 200 -F <name>.cm
   <model.cmfinder.stk>``; stdout (build summary) is captured to
   ``<name>.build.summary``.  No ``-n`` is passed, so Infernal names the CM
   after the alignment file (``model.cmfinder.stk`` -> ``model.cmfinder``),
   matching production.
2. **cmcalibrate** (the ``Calibrate=true`` branch of the same tool step):
   ``cmcalibrate -L 0.5 --beta 1e-15 --seed 181 --gtailn 250 --ltailn 750
   [--cpu N] <name>.cm`` — rewrites the CM **in place** (no ``-F`` exists for
   cmcalibrate); stdout (tail-fit summary) is captured to
   ``<name>.cm.calibrate.summary``.
3. **cmsearch** (workflow steps 10/17, ``infernal_cmsearch`` tool):
   ``cmsearch --nohmm -g --toponly --mxsize 128 --smxsize 128 --tblout
   <name>.cmsearch.tbl <name>.cm <data.fasta.scan>``; stdout (hit-score table
   and alignments) is captured to ``<name>.cmsearch.out``.

Reference wiring: ``reference/GraphClust-2/workflows/GraphClust_main_1r.ga``
(steps 9/10; identical in ``_2r.ga`` steps 16/17 and ``GraphClust-MotifFinder.
ga``) and ``reference/GraphClust-1/gc_cmsearch.pl``.

Fidelity notes
--------------
* **cmsearch thresholds**: the workflow passes none — cmsearch runs at its
  defaults (reporting ``-E 10``).  The production filtering
  (``cm_max_eval=0.001``, ``cm_min_bitscore=20``) happens downstream in the
  collection stage, not here.  ``cut_ga/cut_nc/cut_tc`` are all false,
  ``--noali``/``-A``/``--anytrunc``/``--verbose`` are not passed.
* **``cm_opts``/``histdb`` is a Galaxy UI convention, not a CLI flag**: the
  ``cm_opts`` conditional wraps the ``cmfile`` input (``histdb`` = "dataset in
  the history", the same convention as the BLAST tools); in the workflow the
  cmfile is a ConnectedValue from the cmbuild step.  Infernal 1.1.5's
  cmsearch has no ``--histdb`` option (verified with ``--devhelp``).
* **``outfile`` = tblout content**: the workflow feeds step 10's ``outfile``
  dataset into ``glob_report``'s ``cmsearch_results`` (``format="tabular"``),
  and ``glob_res.pl`` parses fixed-column lines (SEQID ``$line[0]``, START
  ``$line[7]``, STOP ``$line[8]``, BITSCORE ``$line[14]``, EVALUE
  ``$line[15]``, ``#``-comments skipped) — that is the ``--tblout`` layout,
  confirmed by the glob_report test-data ``1.tabular``/``2.tabular``.  The
  human-readable stdout table does not parse under those indices, so the
  stage hands the ``--tblout`` file downstream and keeps stdout for
  diagnostics.
* **p7 filter flags are byte-no-ops**: building with and without
  ``--p7ere 0.38 --EmN 200 --EvN 200 --ElfN 200 --EgfN 200`` yields
  identical CM model bytes (probe-verified, COM command-history lines
  excluded).  They are passed anyway for fidelity — the workflow's
  ``controlling_filter_p7_hmm`` parameter carries exactly these values, and
  the CM's embedded COM lines record them.
* **calibration is mandatory**: cmsearch aborts with rc=1 ("no E-value
  parameters were read for CM ... run cmcalibrate") on an uncalibrated CM —
  with or without ``-T``/``--nohmm`` (probe-verified).  Hence
  ``InfernalParams.calibrate=False`` skips cmsearch entirely (a header-only
  tblout is written so downstream file contracts hold) with a loud warning.
* **seeded calibration is deterministic and thread-count invariant**: two
  builds calibrated with the same seed produce identical CM *model* bytes,
  and ``--cpu 1``/``--cpu 4``/default agree (probe-verified).  The CM file
  itself also embeds ``DATE`` (build/calibration timestamp) and ``COM``
  (command-history) lines, which differ between runs — compare model bytes
  with those lines stripped.  ``calibrate_cpu=None`` (default) omits ``--cpu``
  exactly like the production tool; raising it only speeds things up.
* **cmsearch exit codes**: zero hits still exit 0 (probe-verified), and the
  hit set is thread-count invariant (``--cpu 1`` vs ``--cpu 8``: identical
  tblout bodies, probe-verified).  No ``--cpu`` is passed, matching the
  workflow (Infernal auto-detects).
* ``--beta`` is the QDB tail-loss probability, ``--gtailn``/``--ltailn`` the
  histogram tails fitted for glocal/local modes (their defaults are 250/750 —
  the workflow passes them explicitly, as does this stage).  The workflow's
  ``gc`` calibration option is an unresolved RuntimeValue (and cmcalibrate's
  ``--gc`` takes a *file*), so it is not passed.  ``-L`` is the random-seq
  search length in Mb (default 1.6; workflow uses 0.5).
* the cmbuild ``noss``/``is_summery_output``/``refining_opts`` parameters are
  false/empty in the workflow (nothing emitted); ``--noss`` would ignore the
  alignment's SS_cons and is NOT passed.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from ..utils import ensure_dir, log, run_cmd

__all__ = [
    "InfernalParams",
    "InfernalResult",
    "cm_name_from_stk",
    "run_cmbuild",
    "run_cmcalibrate",
    "run_cmsearch",
    "run_infernal",
    "parse_tblout_hits",
]

_DONE_MARKER = ".infernal.done"


@dataclass
class InfernalParams:
    """Infernal invocation parameters; defaults are the GraphClust-2
    workflow's tool_state values (identical across 1r/2r/MotifFinder)."""

    # cmbuild: model_construction_opts=--fast symfrac=0.5,
    # relative_weights_opts=--wpb, effective_opts=--enone
    fast: bool = True
    symfrac: float = 0.5
    wpb: bool = True
    enone: bool = True
    # cmbuild controlling_filter_p7_hmm dict (byte-no-ops, passed for fidelity)
    p7ere: float = 0.38
    p7_ml: bool = False
    emn: int = 200
    evn: int = 200
    elfn: int = 200
    egfn: int = 200
    # cmcalibrate (Calibrate=true branch); calibrate_cpu=None -> omit --cpu
    calibrate: bool = True
    calibrate_l: float = 0.5
    calibrate_beta: str = "1e-15"
    calibrate_seed: int = 181
    calibrate_gtailn: int = 250
    calibrate_ltailn: int = 750
    calibrate_cpu: int | None = None
    # cmsearch: acceleration_huristics=--nohmm, g=true, toponly=true,
    # mxsize/smxsize=128; no score/E-value thresholds (filtering is downstream)
    nohmm: bool = True
    glocal: bool = True
    toponly: bool = True
    mxsize: int = 128
    smxsize: int = 128


@dataclass
class InfernalResult:
    outdir: Path
    model_name: str
    cm: Path
    build_summary: Path
    tblout: Path
    search_stdout: Path
    calibrate_summary: Path | None
    calibrated: bool
    n_hits: int


def cm_name_from_stk(stk: Path | str) -> str:
    """Infernal's default CM name: the alignment filename minus its last
    extension (``model.cmfinder.stk`` -> ``model.cmfinder``)."""
    return re.sub(r"\.[^.]+$", "", Path(stk).name)


def _count_tblout_hits(tblout: Path) -> int:
    if not tblout.exists():
        return 0
    n = 0
    with open(tblout) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                n += 1
    return n


def parse_tblout_hits(tblout: Path | str) -> list[dict[str, str]]:
    """Parse an Infernal ``--tblout`` file the way ``glob_res.pl`` does:
    skip ``#`` comment lines, ``split(" ")`` each hit line and pick the
    columns the collector reads (SEQID/START/STOP/BITSCORE/EVALUE)."""
    hits: list[dict[str, str]] = []
    with open(tblout) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split(" ")
            fields = [f for f in fields if f]  # perl split(" ") drops empties
            hits.append(
                {
                    "SEQID": fields[0],
                    "START": fields[7],
                    "STOP": fields[8],
                    "STRAND": fields[9],
                    "BITSCORE": fields[14],
                    "EVALUE": fields[15],
                    "raw": fields,
                }
            )
    return hits


def run_cmbuild(
    stk: Path | str,
    outdir: Path | str,
    params: InfernalParams | None = None,
    *,
    name: str | None = None,
) -> tuple[Path, Path]:
    """Build the covariance model; returns ``(cm_path, summary_path)``.

    The build summary (cmbuild's stdout) is captured to
    ``<name>.build.summary`` like the Galaxy tool's summary dataset.
    """
    params = params or InfernalParams()
    stk = Path(stk)
    outdir = ensure_dir(Path(outdir))
    name = name or cm_name_from_stk(stk)
    cm = outdir / f"{name}.cm"
    summary = outdir / f"{name}.build.summary"

    cmd: list[str] = ["cmbuild"]
    if params.fast:
        cmd.append("--fast")
    cmd += ["--symfrac", str(params.symfrac)]
    if params.wpb:
        cmd.append("--wpb")
    if params.enone:
        cmd.append("--enone")
    # p7 filter flags (workflow controlling_filter_p7_hmm; byte-no-ops here
    # but recorded in the CM's COM history lines)
    cmd += ["--p7ere", str(params.p7ere)]
    if params.p7_ml:
        cmd.append("--p7ml")
    cmd += [
        "--EmN", str(params.emn),
        "--EvN", str(params.evn),
        "--ElfN", str(params.elfn),
        "--EgfN", str(params.egfn),
        "-F", str(cm), str(stk),
    ]
    result = run_cmd(cmd, capture=True)
    summary.write_text(result.stdout or "")
    if result.stderr:
        log.debug("cmbuild stderr: %s", result.stderr)
    log.info("cmbuild: %s -> %s", stk.name, cm.name)
    return cm, summary


def run_cmcalibrate(
    cm: Path | str,
    outdir: Path | str,
    params: InfernalParams | None = None,
    *,
    name: str | None = None,
) -> Path:
    """Fit the E-value null model **in place** on the CM; returns the path of
    the captured tail-fit summary (``<name>.cm.calibrate.summary``).

    cmcalibrate has no ``-F``; it overwrites its own input CM (probe-verified).
    With a fixed seed the result is deterministic and independent of the
    ``--cpu`` count (probe-verified).
    """
    params = params or InfernalParams()
    cm = Path(cm)
    outdir = ensure_dir(Path(outdir))
    name = name or re.sub(r"\.[^.]+$", "", cm.name)
    summary = outdir / f"{name}.cm.calibrate.summary"

    cmd = [
        "cmcalibrate",
        "-L", str(params.calibrate_l),
        "--beta", params.calibrate_beta,
        "--seed", str(params.calibrate_seed),
        "--gtailn", str(params.calibrate_gtailn),
        "--ltailn", str(params.calibrate_ltailn),
    ]
    if params.calibrate_cpu is not None:
        cmd += ["--cpu", str(params.calibrate_cpu)]
    cmd.append(str(cm))
    result = run_cmd(cmd, capture=True)
    summary.write_text(result.stdout or "")
    if result.stderr:
        log.debug("cmcalibrate stderr: %s", result.stderr)
    log.info("cmcalibrate: %s (L=%s, seed=%s) — CM rewritten in place",
             cm.name, params.calibrate_l, params.calibrate_seed)
    return summary


def run_cmsearch(
    cm: Path | str,
    seqdb: Path | str,
    outdir: Path | str,
    params: InfernalParams | None = None,
    *,
    name: str | None = None,
) -> tuple[Path, Path, int]:
    """Search ``seqdb`` with the CM; returns ``(tblout, stdout_path, n_hits)``.

    No score/E-value thresholds are passed (workflow behaviour): cmsearch
    reports everything below its default ``-E 10`` and the collection stage
    applies ``cm_max_eval``/``cm_min_bitscore``.  The seqdb must be a
    *calibrated-CM-compatible* database — in production the preprocessing
    ``data.fasta.scan`` (headers ``>SEQ<idx> ORIGID ... ORIGHEAD ...``), whose
    target names land in tblout column 0 for the collector.  Requires a
    calibrated CM (Infernal 1.1.5 aborts otherwise).
    """
    params = params or InfernalParams()
    cm = Path(cm)
    seqdb = Path(seqdb)
    outdir = ensure_dir(Path(outdir))
    name = name or re.sub(r"\.[^.]+$", "", cm.name)
    tblout = outdir / f"{name}.cmsearch.tbl"
    stdout = outdir / f"{name}.cmsearch.out"

    cmd = ["cmsearch"]
    if params.nohmm:
        cmd.append("--nohmm")
    if params.glocal:
        cmd.append("-g")
    if params.toponly:
        cmd.append("--toponly")
    cmd += [
        "--mxsize", str(params.mxsize),
        "--smxsize", str(params.smxsize),
        "--tblout", str(tblout),
        str(cm), str(seqdb),
    ]
    result = run_cmd(cmd, capture=True)
    stdout.write_text(result.stdout or "")
    if result.stderr:
        log.debug("cmsearch stderr: %s", result.stderr)
    n_hits = _count_tblout_hits(tblout)
    log.info("cmsearch: %d hit(s) for %s in %s", n_hits, name, seqdb.name)
    return tblout, stdout, n_hits


def run_infernal(
    stk: Path | str,
    seqdb: Path | str,
    outdir: Path | str,
    params: InfernalParams | None = None,
    *,
    force: bool = False,
) -> InfernalResult:
    """Run build -> calibrate -> search for one cluster alignment.

    Resume: a ``<name>.infernal.done`` marker in ``outdir`` short-circuits
    the stage (pass ``force=True`` to redo it).  With ``params.calibrate=False``
    the CM is built but cmsearch is skipped (Infernal 1.1.5 requires a
    calibrated CM): a header-only tblout is written so downstream file
    contracts hold, and the result carries ``calibrated=False, n_hits=0``.
    """
    params = params or InfernalParams()
    stk = Path(stk)
    outdir = ensure_dir(Path(outdir))
    name = cm_name_from_stk(stk)

    cm = outdir / f"{name}.cm"
    build_summary = outdir / f"{name}.build.summary"
    calibrate_summary = outdir / f"{name}.cm.calibrate.summary"
    tblout = outdir / f"{name}.cmsearch.tbl"
    stdout = outdir / f"{name}.cmsearch.out"
    marker = outdir / f"{name}{_DONE_MARKER}"

    if marker.exists() and not force:
        log.info("infernal stage already complete for %s — skipping "
                 "(use force=True to redo)", name)
        return InfernalResult(
            outdir=outdir,
            model_name=name,
            cm=cm,
            build_summary=build_summary,
            tblout=tblout,
            search_stdout=stdout,
            calibrate_summary=calibrate_summary
            if calibrate_summary.exists() else None,
            calibrated=True,
            n_hits=_count_tblout_hits(tblout),
        )

    cm, build_summary = run_cmbuild(stk, outdir, params, name=name)

    if not params.calibrate:
        log.warning(
            "calibrate=False: cmsearch is skipped — Infernal 1.1.5 refuses "
            "to search with an uncalibrated CM (no E-value parameters). The "
            "tblout is written header-only; downstream stages will see zero "
            "hits for %s.", name,
        )
        tblout.write_text(
            "# cmsearch skipped: CM not calibrated (InfernalParams.calibrate"
            "=False)\n# Infernal 1.1.5 cmsearch requires a calibrated CM.\n"
        )
        stdout.write_text("")
        return InfernalResult(
            outdir=outdir,
            model_name=name,
            cm=cm,
            build_summary=build_summary,
            tblout=tblout,
            search_stdout=stdout,
            calibrate_summary=None,
            calibrated=False,
            n_hits=0,
        )

    calibrate_summary = run_cmcalibrate(cm, outdir, params, name=name)
    tblout, stdout, n_hits = run_cmsearch(cm, seqdb, outdir, params, name=name)
    marker.write_text("calibrated\n")
    return InfernalResult(
        outdir=outdir,
        model_name=name,
        cm=cm,
        build_summary=build_summary,
        tblout=tblout,
        search_stdout=stdout,
        calibrate_summary=calibrate_summary,
        calibrated=True,
        n_hits=n_hits,
    )