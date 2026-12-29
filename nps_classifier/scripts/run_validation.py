#!/usr/bin/env python3
"""
Run the Table 1 and PiHKAL validation sets and write reports to results/.

Usage:
    python scripts/run_validation.py
    python scripts/run_validation.py --input <csv> --name <label>
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import subprocess
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import rdkit

from engine import __version__
from engine.input_checks import collect_input_warnings_from_smiles
from engine.matching import check_smiles
from engine.scoring import classify_confidence


RESULTS_DIR = ROOT / "results"
DATA_CSV = ROOT / "data" / "pihkal_179.csv"

TABLE1 = [
    ("MDMA", "CNC(C)Cc1ccc2OCOc2c1", "Match"),
    ("2C-B", "NCCc1cc(OC)c(Br)cc1OC", "Match"),
    ("2C-I", "NCCc1cc(OC)c(I)cc1OC", "Match"),
    ("Mescaline", "COc1cc(CCN)cc(OC)c1OC", "Match"),
    ("DOB", "CC(N)Cc1cc(OC)c(Br)cc1OC", "Match"),
    ("DOM", "CC(N)Cc1cc(OC)c(C)cc1OC", "Match"),
    ("PMA", "CC(N)Cc1ccc(OC)cc1", "Match"),
    ("25I-NBOMe", "COc1ccccc1CNCCc1cc(OC)c(I)cc1OC", "No match"),
    ("4-Fluoroamphetamine", "NC(C)Cc1ccc(F)cc1", "Match"),
    ("Tyramine", "NCCc1ccc(O)cc1", "No match"),
    ("Methoxyphenamine", "CNC(C)Cc1ccccc1OC", "Excluded"),
    ("Amphetamine", "NC(C)Cc1ccccc1", "No match"),
    ("Methamphetamine", "CNC(C)Cc1ccccc1", "No match"),
    ("Caffeine", "Cn1c(=O)c2c(ncn2C)n(C)c1=O", "No match"),
    ("Paracetamol", "CC(=O)Nc1ccc(O)cc1", "No match"),
]

FUSED_RING_NUMBERS = {28, 29, 30, 31, 79, 80, 82, 83, 84, 86}

ORIGINAL_POSITIVE = {"controlled", "contains_deuterium"}
CURRENT_POSITIVE = {"covered", "contains_deuterium"}
EXTERNAL_ALLOWED = {"covered", "not_covered", "unsure"}


def git_commit() -> str:
    railway = os.environ.get("RAILWAY_GIT_COMMIT_SHA", "").strip()
    if railway:
        return railway[:7]
    try:
        completed = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT.parent,
            check=False,
            capture_output=True,
            text=True,
            timeout=2,
        )
    except (OSError, subprocess.TimeoutExpired):
        return "unknown"
    if completed.returncode != 0:
        return "unknown"
    return completed.stdout.strip() or "unknown"


def header_lines(extra: list[str] | None = None) -> list[str]:
    lines = [
        f"App version: {__version__}",
        f"Git commit: {git_commit()}",
        f"RDKit version: {rdkit.__version__}",
        f"Date: {date.today().isoformat()}",
    ]
    if extra:
        lines.extend(extra)
    return lines


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def classify_row(smiles: str) -> dict:
    results = check_smiles(smiles)
    warnings = collect_input_warnings_from_smiles(smiles)
    if not results:
        return {
            "result": "No match",
            "confidence": "None",
            "similarity": 0.0,
            "closest_reference": "",
            "reasons": "Could not parse SMILES",
            "warnings": "; ".join(warnings),
            "matched": False,
            "excluded": False,
            "parsed": False,
        }
    r = next(x for x in results if x.class_name == "phenethylamines")
    if r.excluded:
        result = "Excluded"
    elif r.matched:
        result = "Match"
    else:
        result = "No match"
    return {
        "result": result,
        "confidence": classify_confidence(r.matched, r.excluded, r.similarity_score),
        "similarity": r.similarity_score,
        "closest_reference": r.closest_reference,
        "reasons": "; ".join(r.rejection_reasons),
        "warnings": "; ".join(warnings),
        "matched": r.matched and not r.excluded,
        "excluded": r.excluded,
        "parsed": True,
    }


def write_text(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_table1() -> list[dict]:
    rows = []
    for compound, smiles, expected in TABLE1:
        classified = classify_row(smiles)
        rows.append({
            "compound": compound,
            "SMILES": smiles,
            "expected": expected,
            **classified,
        })
    return rows


def write_table1(rows: list[dict]) -> None:
    csv_path = RESULTS_DIR / "table1.csv"
    fieldnames = [
        "compound", "SMILES", "expected", "result", "confidence",
        "similarity", "closest_reference", "reasons", "warnings",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        for line in header_lines():
            handle.write(f"# {line}\n")
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "compound": row["compound"],
                "SMILES": row["SMILES"],
                "expected": row["expected"],
                "result": row["result"],
                "confidence": row["confidence"],
                "similarity": f"{row['similarity']:.3f}",
                "closest_reference": row["closest_reference"],
                "reasons": row["reasons"],
                "warnings": row["warnings"],
            })

    md = ["# Table 1 validation", ""]
    md.extend(f"- {line}" for line in header_lines())
    md.extend(["", "| compound | SMILES | expected | result | confidence | max similarity | closest reference | rejection reasons | warnings |",
               "|---|---|---|---|---|---|---|---|---|"])
    for row in rows:
        md.append(
            "| {compound} | `{smiles}` | {expected} | {result} | {confidence} | {sim} | {closest} | {reasons} | {warnings} |".format(
                compound=row["compound"],
                smiles=row["SMILES"],
                expected=row["expected"],
                result=row["result"],
                confidence=row["confidence"],
                sim=f"{row['similarity']:.3f}",
                closest=row["closest_reference"] or "—",
                reasons=row["reasons"] or "—",
                warnings=row["warnings"] or "—",
            )
        )
    write_text(RESULTS_DIR / "table1.md", md)


def expected_positive_original(category: str) -> bool:
    return category in ORIGINAL_POSITIVE


def expected_positive_current(category: str) -> bool:
    return category in CURRENT_POSITIVE


def confusion_counts(rows: list[dict], expected_key: str, positive_fn) -> dict:
    scored = [r for r in rows if r.get("_scored", True)]
    tp = sum(1 for r in scored if positive_fn(r[expected_key]) and r["_matched"])
    fn = sum(1 for r in scored if positive_fn(r[expected_key]) and not r["_matched"])
    fp = sum(1 for r in scored if not positive_fn(r[expected_key]) and r["_matched"])
    tn = sum(1 for r in scored if not positive_fn(r[expected_key]) and not r["_matched"])
    sensitivity = tp / (tp + fn) if (tp + fn) else 0.0
    specificity = tn / (tn + fp) if (tn + fp) else 0.0
    return {
        "tp": tp,
        "fn": fn,
        "fp": fp,
        "tn": tn,
        "sensitivity": sensitivity,
        "specificity": specificity,
    }


def agreement_section(
    title: str,
    rows: list[dict],
    expected_key: str,
    positive_fn,
    positive_label: str,
    agrees_key: str,
) -> list[str]:
    counts = confusion_counts(rows, expected_key, positive_fn)
    disagreements = [r for r in rows if r.get(agrees_key) == "no"]
    lines = [
        f"## {title}",
        "",
        f"Expected positive = {positive_label}. A Match is a predicted positive. Excluded does not count as Match.",
        "",
        "| | Predicted Match | Predicted not Match |",
        "|---|---|---|",
        f"| Expected positive | {counts['tp']} | {counts['fn']} |",
        f"| Expected negative | {counts['fp']} | {counts['tn']} |",
        "",
        f"- Sensitivity: {counts['sensitivity']:.3f} ({counts['tp']}/{counts['tp'] + counts['fn']})",
        f"- Specificity: {counts['specificity']:.3f} ({counts['tn']}/{counts['tn'] + counts['fp']})",
        "",
        "### Disagreements",
        "",
    ]
    if not disagreements:
        lines.append("None.")
    else:
        lines.append("| # | compound | expected | result | reasons |")
        lines.append("|---|---|---|---|---|")
        for r in disagreements:
            number = r.get("number") or r.get("id") or ""
            name = r.get("name") or r.get("compound") or ""
            lines.append(
                f"| {number} | {name} | {r[expected_key]} | {r['result']} | {r['reasons'] or '—'} |"
            )
    return lines


def run_pihkal() -> list[dict]:
    if not DATA_CSV.exists():
        raise FileNotFoundError(f"Missing {DATA_CSV}")
    with DATA_CSV.open(newline="", encoding="utf-8") as handle:
        source_rows = list(csv.DictReader(handle))

    out = []
    for src in source_rows:
        classified = classify_row(src["smiles"])
        original_pos = expected_positive_original(src["expected_original"])
        current_pos = expected_positive_current(src["expected_category"])
        out.append({
            **src,
            "result": classified["result"],
            "confidence": classified["confidence"],
            "similarity": f"{classified['similarity']:.3f}",
            "closest_reference": classified["closest_reference"],
            "reasons": classified["reasons"],
            "warnings": classified["warnings"],
            "agrees_with_expected_original": (
                "yes" if classified["matched"] is original_pos else "no"
            ),
            "agrees_with_expected_category": (
                "yes" if classified["matched"] is current_pos else "no"
            ),
            "_matched": classified["matched"],
            "_scored": True,
        })
    return out


def write_pihkal_csv(rows: list[dict]) -> None:
    fieldnames = [
        "number", "name", "description", "smiles", "smiles_table_s1",
        "expected_original", "expected_category", "july_app_result", "note",
        "result", "confidence", "similarity", "closest_reference",
        "reasons", "warnings",
        "agrees_with_expected_original", "agrees_with_expected_category",
    ]
    path = RESULTS_DIR / "pihkal_179.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        for line in header_lines():
            handle.write(f"# {line}\n")
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_pihkal_summary(rows: list[dict], test_count: int) -> None:
    match_n = sum(1 for r in rows if r["result"] == "Match")
    no_match_n = sum(1 for r in rows if r["result"] == "No match")
    excluded_n = sum(1 for r in rows if r["result"] == "Excluded")

    july_changed = []
    for r in rows:
        if r["july_app_result"] != r["result"]:
            july_changed.append(r)

    by_number = {int(r["number"]): r for r in rows}

    lines = ["# PiHKAL 179 validation summary", ""]
    lines.extend(f"- {line}" for line in header_lines())
    lines.append(f"- Pytest collected: {test_count}")
    lines.extend([
        "",
        "## Counts",
        "",
        f"- Match: {match_n}",
        f"- No match: {no_match_n}",
        f"- Excluded: {excluded_n}",
        f"- Total: {len(rows)}",
        "",
    ])
    lines.extend(agreement_section(
        "Agreement with expected_original (submitted Table S1)",
        rows,
        "expected_original",
        expected_positive_original,
        "`controlled` or `contains_deuterium`",
        "agrees_with_expected_original",
    ))
    lines.extend(["", ""])
    lines.extend(agreement_section(
        "Agreement with expected_category (current expert classification)",
        rows,
        "expected_category",
        expected_positive_current,
        "`covered` or `contains_deuterium`",
        "agrees_with_expected_category",
    ))
    lines.extend([
        "",
        "This set was used during development, so these figures are **not** independent validation figures.",
        "",
        "## Before/after comparison with july_app_result",
        "",
        f"- Compounds whose result changed since July: {len(july_changed)}",
        "",
    ])
    if july_changed:
        lines.append("| # | compound | July | now |")
        lines.append("|---|---|---|---|")
        for r in july_changed:
            lines.append(f"| {r['number']} | {r['name']} | {r['july_app_result']} | {r['result']} |")
    else:
        lines.append("No changes.")

    lines.extend(["", "## Status checks", ""])

    for number, label in ((110, "EDMA"), (120, "MEDA")):
        row = by_number[number]
        ok = row["agrees_with_expected_category"] == "yes"
        lines.append(
            f"- #{number} {label}: result={row['result']}, expected={row['expected_category']}, "
            f"{'agrees (should now agree)' if ok else 'DOES NOT AGREE'}"
        )

    row = by_number[167]
    lines.append(
        f"- #167 4T-MMDA-2: result={row['result']}, expected={row['expected_category']}, "
        f"agrees={row['agrees_with_expected_category']}. "
        f"Expert re-assessment: the –S–CH2–O– bridge is bivalent and not alkylenedioxy, "
        f"so not covered by clause (l). Originally listed as controlled in Table S1. "
        f"Reasons: {row['reasons'] or '—'}"
    )

    fused_ok = True
    fused_bits = []
    for number in sorted(FUSED_RING_NUMBERS):
        row = by_number[number]
        is_no = row["result"] == "No match"
        fused_ok = fused_ok and is_no
        fused_bits.append(f"#{number} {row['result']}")
    lines.append(
        "- Fused-ring compounds (#28–31, #79, #80, #82–84, #86): "
        + ("all No match" if fused_ok else "NOT all No match")
        + " — "
        + ", ".join(fused_bits)
    )

    write_text(RESULTS_DIR / "pihkal_summary.md", lines)


def pytest_count() -> int:
    completed = subprocess.run(
        [sys.executable, "-m", "pytest", "tests/", "--collect-only", "-q"],
        cwd=ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    for line in reversed(completed.stdout.splitlines()):
        if "collected" in line:
            parts = line.strip().split()
            if parts and parts[0].isdigit():
                return int(parts[0])
    return 0


def load_external_rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit("Input CSV has no header row.")
        required = {"id", "name", "smiles", "expected"}
        missing = required - set(reader.fieldnames)
        if missing:
            raise SystemExit(f"Input CSV is missing columns: {', '.join(sorted(missing))}")
        rows = list(reader)

    blank = [
        row.get("id") or f"row {index}"
        for index, row in enumerate(rows, start=2)
        if not (row.get("expected") or "").strip()
    ]
    if blank:
        raise SystemExit(
            "Refusing to run: expected is blank for "
            + ", ".join(blank)
            + ". The expert classification must exist before the app is run."
        )

    unknown = sorted({
        (row.get("expected") or "").strip()
        for row in rows
        if (row.get("expected") or "").strip() not in EXTERNAL_ALLOWED
    })
    if unknown:
        raise SystemExit(
            "Refusing to run: expected must be covered, not_covered, or unsure. "
            f"Found: {', '.join(unknown)}"
        )
    return rows


def run_external(path: Path, label: str, file_hash: str) -> list[dict]:
    source_rows = load_external_rows(path)
    out = []
    for src in source_rows:
        classified = classify_row(src["smiles"])
        expected = src["expected"].strip()
        unsure = expected == "unsure"
        expected_pos = expected == "covered"
        agrees = ""
        if not unsure:
            agrees = "yes" if classified["matched"] is expected_pos else "no"
        out.append({
            "id": src["id"],
            "name": src["name"],
            "smiles": src["smiles"],
            "expected": expected,
            "notes": src.get("notes", ""),
            "result": classified["result"],
            "confidence": classified["confidence"],
            "similarity": f"{classified['similarity']:.3f}",
            "closest_reference": classified["closest_reference"],
            "reasons": classified["reasons"],
            "warnings": classified["warnings"],
            "agrees_with_expected": agrees,
            "_matched": classified["matched"],
            "_scored": not unsure,
            "_parsed": classified["parsed"],
        })
    write_external_csv(out, label, file_hash)
    write_external_summary(out, label, file_hash)
    return out


def write_external_csv(rows: list[dict], label: str, file_hash: str) -> None:
    fieldnames = [
        "id", "name", "smiles", "expected", "notes",
        "result", "confidence", "similarity", "closest_reference",
        "reasons", "warnings", "agrees_with_expected",
    ]
    path = RESULTS_DIR / f"{label}.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        for line in header_lines([f"Input SHA-256: {file_hash}"]):
            handle.write(f"# {line}\n")
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_external_summary(rows: list[dict], label: str, file_hash: str) -> None:
    match_n = sum(1 for r in rows if r["result"] == "Match")
    no_match_n = sum(1 for r in rows if r["result"] == "No match")
    excluded_n = sum(1 for r in rows if r["result"] == "Excluded")
    unsure_rows = [r for r in rows if r["expected"] == "unsure"]
    unparsed = [r for r in rows if not r["_parsed"]]

    def expected_positive(category: str) -> bool:
        return category == "covered"

    lines = [f"# {label} validation summary", ""]
    lines.extend(f"- {line}" for line in header_lines([f"Input SHA-256: {file_hash}"]))
    lines.extend([
        "",
        "## Counts",
        "",
        f"- Match: {match_n}",
        f"- No match: {no_match_n}",
        f"- Excluded: {excluded_n}",
        f"- Unsure (listed, not scored): {len(unsure_rows)}",
        f"- Unparseable SMILES: {len(unparsed)}",
        f"- Total: {len(rows)}",
        "",
    ])
    lines.extend(agreement_section(
        "Agreement with expected",
        rows,
        "expected",
        expected_positive,
        "`covered`",
        "agrees_with_expected",
    ))
    lines.extend(["", "## Unsure rows", ""])
    if not unsure_rows:
        lines.append("None.")
    else:
        lines.append("| id | name | SMILES | result | notes |")
        lines.append("|---|---|---|---|---|")
        for r in unsure_rows:
            lines.append(
                f"| {r['id']} | {r['name']} | `{r['smiles']}` | {r['result']} | {r['notes'] or '—'} |"
            )

    lines.extend(["", "## Unparseable SMILES", ""])
    if not unparsed:
        lines.append("None.")
    else:
        lines.append("| id | name | SMILES |")
        lines.append("|---|---|---|")
        for r in unparsed:
            lines.append(f"| {r['id']} | {r['name']} | `{r['smiles']}` |")

    write_text(RESULTS_DIR / f"{label}_summary.md", lines)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Table 1 and PiHKAL validation, or an external CSV set.",
    )
    parser.add_argument("--input", type=Path, help="External validation CSV")
    parser.add_argument("--name", help="Label used for results/<label>.csv")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    RESULTS_DIR.mkdir(exist_ok=True)

    if args.input or args.name:
        if not args.input or not args.name:
            print("Both --input and --name are required for external-set mode.", file=sys.stderr)
            return 2
        if not args.input.exists():
            print(f"Missing input file: {args.input}", file=sys.stderr)
            return 2
        file_hash = sha256_file(args.input)
        print(f"Input SHA-256: {file_hash}")
        try:
            run_external(args.input, args.name, file_hash)
        except SystemExit as exc:
            print(str(exc), file=sys.stderr)
            return 2
        print(f"Wrote {RESULTS_DIR / (args.name + '.csv')}")
        print(f"Wrote {RESULTS_DIR / (args.name + '_summary.md')}")
        return 0

    table_rows = run_table1()
    write_table1(table_rows)

    pihkal_rows = run_pihkal()
    write_pihkal_csv(pihkal_rows)
    write_pihkal_summary(pihkal_rows, pytest_count())

    print(f"Wrote {RESULTS_DIR / 'table1.csv'}")
    print(f"Wrote {RESULTS_DIR / 'table1.md'}")
    print(f"Wrote {RESULTS_DIR / 'pihkal_179.csv'}")
    print(f"Wrote {RESULTS_DIR / 'pihkal_summary.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
