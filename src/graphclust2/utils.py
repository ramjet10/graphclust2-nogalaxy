"""Shared helpers: logging, subprocess execution, small utilities."""

from __future__ import annotations

import logging
import os
import shutil
import subprocess
from pathlib import Path
from typing import Sequence

log = logging.getLogger("graphclust2")


def setup_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s: %(message)s",
        datefmt="%H:%M:%S",
    )


def which(name: str) -> str:
    """Return the full path of an executable or raise a helpful error."""
    path = shutil.which(name)
    if path is None:
        raise FileNotFoundError(
            f"Required executable '{name}' not found on PATH. "
            "Install the pixi environment: pixi install --feature tools"
        )
    return path


def run_cmd(
    cmd: Sequence[str] | str,
    *,
    cwd: Path | str | None = None,
    check: bool = True,
    capture: bool = False,
    shell: bool = False,
    env: dict | None = None,
) -> subprocess.CompletedProcess:
    """Run an external command.

    By default stdout/stderr are inherited (streamed to the console); with
    ``capture=True`` they are returned in the CompletedProcess result.
    """
    if isinstance(cmd, (list, tuple)):
        cmd = [str(c) for c in cmd]
    log.debug("RUN: %s", cmd if isinstance(cmd, str) else " ".join(cmd))
    run_env = dict(os.environ)
    if env:
        run_env.update(env)
    result = subprocess.run(
        cmd,
        cwd=cwd,
        shell=shell,
        env=run_env,
        check=False,
        text=True,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
    )
    if check and result.returncode != 0:
        msg = f"Command failed ({result.returncode}): {cmd}"
        if capture:
            msg += f"\n--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}"
        raise RuntimeError(msg)
    return result


def ensure_dir(path: Path | str) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def format_stats(stats: dict[str, object], title: str = "STATS") -> str:
    width = max(len(k) for k in stats) + 2
    lines = ["", "#" * 71, f" {title}", ""]
    for k, v in stats.items():
        lines.append(f" {k.ljust(width)}: {v}")
    lines.append("#" * 71)
    return "\n".join(lines)