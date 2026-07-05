"""R subprocess bridge for methods that require R packages (MRPRESSO, mr.raps, etc.).

Degrades gracefully when R is absent: all public functions return
{"available": False, "reason": ...} rather than raising.
"""

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Optional

import pandas as pd

# Common Windows/Unix install locations searched when Rscript is not on PATH.
_RSCRIPT_GLOBS = (
    r"C:\Program Files\R\R-*\bin\x64\Rscript.exe",
    r"C:\Program Files\R\R-*\bin\Rscript.exe",
    r"D:\ProgramData\R-*\bin\x64\Rscript.exe",
    r"D:\ProgramData\R-*\bin\Rscript.exe",
    "/usr/bin/Rscript",
    "/usr/local/bin/Rscript",
    "/opt/R/*/bin/Rscript",
)


def _resolve_rscript() -> Optional[str]:
    """Locate the Rscript executable.

    Order: $CAUSALMCP_RSCRIPT / $RSCRIPT env var, then PATH, then common
    install locations (globbed). Returns None if not found.
    """
    for var in ("CAUSALMCP_RSCRIPT", "RSCRIPT"):
        p = os.environ.get(var, "")
        if p and Path(p).is_file():
            return p
    found = shutil.which("Rscript")
    if found:
        return found
    import glob
    for pattern in _RSCRIPT_GLOBS:
        matches = sorted(glob.glob(pattern), reverse=True)  # prefer newest
        if matches:
            return matches[0]
    return None


def r_available() -> bool:
    """Return True iff an Rscript executable can be located."""
    return _resolve_rscript() is not None


def run_r(
    script: str,
    inputs: dict[str, pd.DataFrame] | None = None,
    outputs: list[str] | None = None,
    timeout: float = 300,
) -> dict[str, Any]:
    """Run an R script via Rscript --vanilla.

    Parameters
    ----------
    script:
        R code to execute.  Input DataFrames are pre-loaded as variables
        matching their key names; output names are read back from CSV or JSON
        files written by the script.
    inputs:
        Mapping of R variable name → DataFrame.  Each is written to
        ``<name>.csv`` in the temp directory and loaded into R before the
        script body runs.
    outputs:
        Names of files the script writes.  ``<name>.csv`` is read into a
        DataFrame; ``<name>.json`` is parsed as a dict.  Missing files yield
        None for that key.
    timeout:
        Wall-clock seconds before subprocess is killed.

    Returns
    -------
    dict with keys:
        available (bool), error (bool), reason (str, on failure),
        stdout (str), stderr (str), plus one key per requested output.
    When R is not installed, returns {"available": False, "reason": ...} only.
    """
    rscript = _resolve_rscript()
    if rscript is None:
        return {"available": False, "reason": "Rscript not found on PATH"}

    if inputs is None:
        inputs = {}
    if outputs is None:
        outputs = []

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # Write input DataFrames to CSV
        for name, df in inputs.items():
            df.to_csv(tmp / f"{name}.csv", index=False)

        # Preamble: set wd, load each input
        lines = [f'setwd("{tmp.as_posix()}")']
        for name in inputs:
            lines.append(f'{name} <- read.csv("{name}.csv", stringsAsFactors = FALSE)')
        lines.append("")
        lines.append(script)

        script_path = tmp / "_script.R"
        script_path.write_text("\n".join(lines), encoding="utf-8")

        try:
            proc = subprocess.run(
                [rscript, "--vanilla", str(script_path)],
                capture_output=True,
                text=True,
                timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            return {
                "available": True,
                "error": True,
                "reason": f"R script timed out after {timeout}s",
            }
        except OSError as exc:
            return {"available": True, "error": True, "reason": str(exc)}

        if proc.returncode != 0:
            return {
                "available": True,
                "error": True,
                "reason": proc.stderr.strip() or f"Rscript exited with code {proc.returncode}",
                "stdout": proc.stdout,
                "stderr": proc.stderr,
            }

        result: dict[str, Any] = {
            "available": True,
            "error": False,
            "stdout": proc.stdout,
            "stderr": proc.stderr,
        }
        for name in outputs:
            csv_path = tmp / f"{name}.csv"
            json_path = tmp / f"{name}.json"
            if csv_path.exists():
                result[name] = pd.read_csv(csv_path)
            elif json_path.exists():
                result[name] = json.loads(json_path.read_text(encoding="utf-8"))
            else:
                result[name] = None

        return result
