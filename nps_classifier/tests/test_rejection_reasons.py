"""
tests.test_rejection_reasons — every No match carries a plain-language reason.
"""

from pathlib import Path

import csv
import pytest

from engine.matching import check_smiles
from engine.models import MatchResult


DATA_CSV = Path(__file__).resolve().parent.parent / "data" / "pihkal_179.csv"


def _phen_result(results: list[MatchResult]) -> MatchResult:
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


def _reasons(smiles: str) -> tuple[MatchResult, str]:
    r = _phen_result(check_smiles(smiles))
    assert r.matched is False
    assert r.rejection_reasons, f"No rejection reason for {smiles}"
    return r, " ".join(r.rejection_reasons)


def test_no_benzene_ring():
    _, text = _reasons("Cn1c(=O)c2c(ncn2C)n(C)c1=O")  # caffeine
    assert "No benzene ring" in text


def test_benzene_but_no_phenethylamine_chain():
    _, text = _reasons("NC1CCc2ccccc21")  # 1-aminoindane
    assert "No phenethylamine backbone" in text

    _, text = _reasons("CC(=O)Nc1ccc(O)cc1")  # paracetamol
    assert "No phenethylamine backbone" in text


def test_protonated_amine():
    _, text = _reasons("[NH3+]CCc1cc(OC)c(Br)cc1OC")
    assert "free base" in text.lower() or "protonated" in text.lower()


def test_beta_substituted():
    _, text = _reasons("COC(CN)c1ccc2c(c1)OCO2")  # BOH
    assert "β-position" in text or "beta" in text.lower()
    assert "CH2" in text


def test_alpha_two_substituents():
    _, text = _reasons("CC(C)(N)Cc1ccc2c(c1)OCO2")  # MDPH
    assert "α-carbon" in text or "alpha" in text.lower()
    assert "two substituents" in text


def test_nitrogen_two_substituents():
    _, text = _reasons("CC(Cc1ccc2c(c1)OCO2)N(C)C")  # MDDM
    assert "nitrogen" in text.lower() or "N-alkyl" in text
    assert "one alkyl" in text.lower() or "two substituents" in text


def test_side_chain_in_ring():
    _, text = _reasons("COc1cc(C2CC2N)c(OC)cc1C")  # DMCPA
    assert "ring" in text.lower()


def test_unsubstituted_backbone():
    for smiles in ("NCCc1ccccc1", "NC(C)Cc1ccccc1", "CNC(C)Cc1ccccc1"):
        _, text = _reasons(smiles)
        assert "No ring substituent" in text
        assert "individually listed" in text


@pytest.mark.skipif(not DATA_CSV.exists(), reason="data/pihkal_179.csv is not present")
def test_every_pihkal_no_match_has_a_reason():
    with DATA_CSV.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert rows
    for row in rows:
        results = check_smiles(row["smiles"])
        r = _phen_result(results)
        if not r.matched and not r.excluded:
            assert r.rejection_reasons, (
                f"#{row['number']} {row['name']} is No match but has no reason"
            )
