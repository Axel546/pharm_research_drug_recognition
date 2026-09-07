#!/usr/bin/env python3
"""
Run all PiHKAL (Shulgin) compounds through the classifier and report results.

Usage:
    python scripts/test_shulgin.py

Requires RDKit. Outputs a summary table and identifies any misclassifications.
Install global-chem for the full 179-compound dataset:
    pip install global-chem
Otherwise uses the built-in subset.
"""

import sys
import os

# Ensure project root is on PYTHONPATH
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from engine.matching import check_smiles


# ---------------------------------------------------------------------------
# Known PiHKAL compounds with expected results
# Compounds with fused non-aromatic rings should be "No Match"
# ---------------------------------------------------------------------------

COMPOUNDS = {
    # === Should match (ring-substituted phenethylamines) ===
    "2C-B": ("NCCc1cc(Br)c(OC)cc1OC", True),
    "2C-C": ("NCCc1cc(Cl)c(OC)cc1OC", True),
    "2C-D": ("NCCc1cc(C)c(OC)cc1OC", True),
    "2C-E": ("NCCc1cc(CC)c(OC)cc1OC", True),
    "2C-F": ("NCCc1cc(F)c(OC)cc1OC", True),
    "2C-I": ("NCCc1cc(I)c(OC)cc1OC", True),
    "2C-P": ("NCCc1cc(CCC)c(OC)cc1OC", True),
    "MDMA": ("CNC(C)Cc1ccc2OCOc2c1", True),
    "MDA": ("NC(C)Cc1ccc2OCOc2c1", True),
    "MDE": ("CCNC(C)Cc1ccc2OCOc2c1", True),
    "DOM": ("CC(N)Cc1ccc(C)c(OC)c1OC", True),
    "DOB": ("CC(N)Cc1ccc(Br)c(OC)c1OC", True),
    "DOI": ("CC(N)Cc1ccc(I)c(OC)c1OC", True),
    "DOC": ("CC(N)Cc1ccc(Cl)c(OC)c1OC", True),
    "DOET": ("CC(N)Cc1ccc(CC)c(OC)c1OC", True),
    "PMA": ("CC(N)Cc1ccc(OC)cc1", True),
    "mescaline": ("COc1cc(CCN)cc(OC)c1OC", True),
    "TMA": ("COc1cc(CC(C)N)cc(OC)c1OC", True),
    "TMA-2": ("COc1cc(CC(C)N)c(OC)cc1OC", True),

    # === Should NOT match (fused non-aromatic rings) ===
    "2C-G-3 (#28)": ("COc1cc(CCN)c(OC)c2c1CCC2", False),
    "2C-G-4 (#29)": ("COc1cc(CCN)c(OC)c2c1CCCC2", False),
    "2C-G-5 (#30)": ("NCCc1cc(OC)c2c(c1OC)CC1CC2C1", False),
    "F-2 (#79)": ("CC(N)Cc1cc(OC)c2c(c1)OCC2", False),
    "F-22 (#80)": ("CC(N)Cc1cc(OC)c2c(c1)OC(C)(C)C2", False),
    "G-3 (#82)": ("COc1cc(CC(C)N)c(OC)c2c1CCC2", False),
    "G-4 (#83)": ("COc1cc(CC(C)N)c(OC)c2c1CCCC2", False),
    "G-5 (#84)": ("NC(C)Cc1cc(OC)c2c(c1OC)CC1CC2C1", False),

    # === Should NOT match (no ring substitution) ===
    "amphetamine": ("NC(C)Cc1ccccc1", False),
    "methamphetamine": ("CNC(C)Cc1ccccc1", False),

    # === Should NOT match (unrelated scaffolds) ===
    "caffeine": ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", False),
    "paracetamol": ("CC(=O)Nc1ccc(O)cc1", False),
}


def main():
    correct = 0
    wrong = 0
    errors = []

    print(f"{'Compound':<25} {'Expected':<12} {'Got':<12} {'Status':<8} Reasons")
    print("-" * 100)

    for name, (smiles, expected) in sorted(COMPOUNDS.items()):
        results = check_smiles(smiles)
        if not results:
            print(f"{name:<25} {'Match' if expected else 'No Match':<12} {'ERROR':<12} {'FAIL':<8} No results returned")
            wrong += 1
            errors.append(name)
            continue

        r = next((r for r in results if r.class_name == "phenethylamines"), None)
        if r is None:
            print(f"{name:<25} {'Match' if expected else 'No Match':<12} {'N/A':<12} {'FAIL':<8} No phenethylamines class")
            wrong += 1
            errors.append(name)
            continue

        got = r.matched
        status = "OK" if got == expected else "FAIL"
        reasons = "; ".join(r.rejection_reasons) if r.rejection_reasons else ""

        if got != expected:
            wrong += 1
            errors.append(name)
        else:
            correct += 1

        print(f"{name:<25} {'Match' if expected else 'No Match':<12} {'Match' if got else 'No Match':<12} {status:<8} {reasons[:50]}")

    print("-" * 100)
    print(f"\nTotal: {correct + wrong} | Correct: {correct} | Wrong: {wrong}")
    if errors:
        print(f"Failures: {', '.join(errors)}")
    else:
        print("All compounds classified correctly!")

    return 0 if wrong == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
