"""calculate_delta_gf.py accepts an input CSV path and keeps its old default."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "calculate_delta_gf.py"


def _run(*args: str, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        cwd=cwd,
        check=False,
        capture_output=True,
        text=True,
        timeout=120,
    )


def test_help_lists_input_argument(tmp_path: Path) -> None:
    proc = _run("--help", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert "input_csv" in proc.stdout
    assert "--input" in proc.stdout
    assert "output_reactivity_oxygen_20250505_150317.csv" in proc.stdout


def test_input_path_argument_is_read(tmp_path: Path) -> None:
    sample = ROOT / "sample_output_reactivity_oxygen.csv"
    out = tmp_path / "delta.csv"
    proc = _run(str(sample), "--output", str(out), cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "smiles,delta_gf"
    assert len(lines) > 1


def test_missing_input_is_a_clear_error(tmp_path: Path) -> None:
    proc = _run("missing.csv", cwd=tmp_path)
    assert proc.returncode == 2
    assert "Input CSV not found: missing.csv" in proc.stderr
