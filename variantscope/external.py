"""Discovery and execution of optional external tools."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

from variantscope.exceptions import AnnotationError, ToolUnavailableError


def bundled_bcftools() -> str | None:
    """Version of the bcftools library compiled into pysam, if importable."""
    try:
        import pysam
        import pysam.bcftools
    except ImportError:
        return None
    return str(getattr(pysam.version, "__bcftools_version__", "unknown"))


def tool_status() -> dict[str, str]:
    """Availability of every optional tool, for reports and ``--version``."""
    bundled = bundled_bcftools()
    status = {"bcftools (bundled with pysam)": bundled or "not available"}
    for name in ("bcftools", "tabix", "snpEff", "vep"):
        status[name] = shutil.which(name) or "not found on PATH"
    return status


def run_command(command: list[str], timeout: int, stdout: Path | None = None) -> None:
    """Run an executable without a shell, raising a readable error on failure."""
    if shutil.which(command[0]) is None:
        raise ToolUnavailableError(f"{command[0]!r} is not installed or not on PATH")
    try:
        if stdout is None:
            done = subprocess.run(command, capture_output=True, text=True, timeout=timeout, check=False)
        else:
            with stdout.open("w", encoding="utf-8") as handle:
                done = subprocess.run(
                    command, stdout=handle, stderr=subprocess.PIPE, text=True, timeout=timeout, check=False
                )
    except subprocess.TimeoutExpired as error:
        raise AnnotationError(f"{command[0]} exceeded the {timeout} s time limit") from error
    if done.returncode:
        detail = (done.stderr or "").strip().splitlines()[-3:]
        raise AnnotationError(f"{command[0]} failed with exit code {done.returncode}: {' | '.join(detail)}")


def run_bcftools(subcommand: str, arguments: list[str], timeout: int = 3600) -> None:
    """Run bcftools through pysam when available, otherwise from PATH."""
    if bundled_bcftools() is None:
        run_command(["bcftools", subcommand, *arguments], timeout)
        return
    import pysam.bcftools
    import pysam.utils

    try:
        getattr(pysam.bcftools, subcommand)(*arguments, catch_stdout=False)
    except pysam.utils.SamtoolsError as error:
        raise AnnotationError(f"bcftools {subcommand} failed: {str(error).strip()[:500]}") from error
