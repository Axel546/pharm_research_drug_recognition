"""
tests.test_named_substituents — named non-qualifying ring substituents.

These labels are annotation only and must not change the match verdict.
"""

import pytest
from rdkit import Chem

from engine.matching import check_smiles
from engine.models import MatchResult
from engine.substituents import analyze_ring_substituents


def _phen_result(results: list[MatchResult]) -> MatchResult:
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


CASES = [
    pytest.param(
        "COc1cc(SC)c(OC)cc1CCN",
        "alkylthio",
        "para",
        id="2C-T — alkylthio para",
    ),
    pytest.param(
        "COc1cc(Sc2ccccc2)c(OC)cc1CC(C)N",
        "arylthio",
        None,
        id="ALEPH-6 — arylthio",
    ),
    pytest.param(
        "COc1cc(C)c(S(C)=O)cc1CC(C)N",
        "alkylsulfinyl",
        None,
        id="TOMSO — alkylsulfinyl",
    ),
    pytest.param(
        "COc1cc([Se]C)c(OC)cc1CCN",
        "alkylselanyl",
        "para",
        id="2C-Se — alkylselanyl para",
    ),
]


@pytest.mark.parametrize("smiles,expected_type,expected_position", CASES)
def test_named_substituent_and_still_match(smiles, expected_type, expected_position):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    subs = analyze_ring_substituents(mol)
    named = [s for s in subs if s["type"] == expected_type]
    assert named, f"Expected type {expected_type} in {subs}"
    assert named[0]["qualifying"] is False
    if expected_position is not None:
        assert named[0]["position"] == expected_position

    r = _phen_result(check_smiles(smiles))
    assert r.matched is True, (
        f"Annotation must not change the verdict; got reasons {r.rejection_reasons}"
    )
