"""Tests for the external-set mode of scripts/run_validation.py."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "run_validation.py"
RESULTS_DIR = ROOT / "results"


def _run(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


def test_blank_expected_is_refused(tmp_path):
    csv_path = tmp_path / "blank.csv"
    csv_path.write_text(
        "id,name,smiles,expected\n"
        "1,MDMA,CNC(C)Cc1ccc2OCOc2c1,\n",
        encoding="utf-8",
    )
    completed = _run(["--input", str(csv_path), "--name", "tmp_blank_expected"])
    assert completed.returncode != 0
    combined = completed.stdout + completed.stderr
    assert "blank" in combined.lower()
    assert not (RESULTS_DIR / "tmp_blank_expected.csv").exists()
    assert not (RESULTS_DIR / "tmp_blank_expected_summary.md").exists()


def test_hash_appears_in_summary(tmp_path):
    csv_path = tmp_path / "external.csv"
    csv_path.write_text(
        "id,name,smiles,expected,notes\n"
        "1,MDMA,CNC(C)Cc1ccc2OCOc2c1,covered,\n"
        "2,Amphetamine,NC(C)Cc1ccccc1,not_covered,\n",
        encoding="utf-8",
    )
    expected_hash = hashlib.sha256(csv_path.read_bytes()).hexdigest()
    label = "tmp_hash_external"
    csv_out = RESULTS_DIR / f"{label}.csv"
    summary_out = RESULTS_DIR / f"{label}_summary.md"
    try:
        completed = _run(["--input", str(csv_path), "--name", label])
        assert completed.returncode == 0, completed.stderr
        assert expected_hash in completed.stdout
        summary = summary_out.read_text(encoding="utf-8")
        assert expected_hash in summary
        assert csv_out.exists()
    finally:
        if csv_out.exists():
            csv_out.unlink()
        if summary_out.exists():
            summary_out.unlink()
