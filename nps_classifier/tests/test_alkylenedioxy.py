"""
tests.test_alkylenedioxy — alkylenedioxy bridges beyond methylenedioxy.

Ethylenedioxy, propylenedioxy, butylenedioxy, longer bridges, and
alkyl-substituted bridges are qualifying alkylenedioxy substituents
and must not be rejected as forbidden fused rings.  Other fused
rings, including –S–CH2–O–, stay rejected.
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


SHOULD_MATCH = [
    pytest.param("CNC(C)Cc1ccc2OCOc2c1", "methylenedioxy", id="MDMA — methylenedioxy"),
    pytest.param("CC(N)Cc1ccc2c(c1)OCO2", "methylenedioxy", id="MDA — methylenedioxy"),
    pytest.param("CNC(C)Cc1ccc2c(c1)OCCO2", "ethylenedioxy", id="EDMA — ethylenedioxy"),
    pytest.param("CC(N)Cc1ccc2c(c1)OCCO2", "ethylenedioxy", id="EDA — ethylenedioxy"),
    pytest.param(
        "COc1cc(CC(C)N)cc2c1OCCO2",
        "ethylenedioxy",
        id="MEDA — ethylenedioxy plus methoxy",
    ),
    pytest.param(
        "CC(N)Cc1ccc2c(c1)OCCCO2",
        "propylenedioxy",
        id="3,4-propylenedioxyamphetamine",
    ),
    pytest.param(
        "CC(N)Cc1ccc2c(c1)OCCCCO2",
        "butylenedioxy",
        id="3,4-butylenedioxyamphetamine",
    ),
    pytest.param(
        "CC(N)Cc1ccc2c(c1)OC(C)(C)O2",
        "alkylenedioxy (substituted)",
        id="2,2-dimethyl-MDA — substituted bridge",
    ),
    pytest.param(
        "CC(N)Cc1ccc2c(c1)OC(CC)O2",
        "alkylenedioxy (substituted)",
        id="ethyl on the bridge — pure alkyl substituent",
    ),
]


SHOULD_REJECT = [
    pytest.param("COc1cc(CCN)c(OC)c2c1CCC2", id="2C-G-3"),
    pytest.param("COc1cc(CCN)c(OC)c2c1CCCC2", id="2C-G-4"),
    pytest.param("COc1cc(CCN)c(OC)c2c1C1CCC2C1", id="2C-G-5"),
    pytest.param("NCCc1cc(OC)c2c(c1OC)cccc2", id="2C-G-N"),
    pytest.param("NC(C)CC1=C(OC)C=C2C(OC(C)C2)=C1", id="F-2"),
    pytest.param("CC(N)Cc1ccc2CCCc2c1", id="indane APDI-type"),
    pytest.param("CC(N)Cc1ccc2CCOc2c1", id="dihydrobenzofuran APDB-type"),
    pytest.param("NC1Cc2ccccc2C1", id="2-aminoindane"),
    pytest.param("NC(C)CC1=C(OC)C=C(SCO2)C2=C1", id="4T-MMDA-2 — S-CH2-O bridge"),
    pytest.param(
        "CC(N)Cc1ccc2c(c1)OC(CO)O2",
        id="CH2OH on the bridge — not a pure alkyl substituent",
    ),
]


@pytest.mark.parametrize("smiles,expected_detail", SHOULD_MATCH)
def test_alkylenedioxy_bridges_match(smiles, expected_detail):
    results = check_smiles(smiles)
    r = _phen_result(results)
    assert r.matched is True, (
        f"Expected Match, got matched={r.matched}. "
        f"Reasons: {r.rejection_reasons}"
    )
    assert not any("fused" in reason.lower() for reason in r.rejection_reasons)

    mol = Chem.MolFromSmiles(smiles)
    subs = analyze_ring_substituents(mol)
    dioxy = [s for s in subs if s["type"] == "alkylenedioxy"]
    assert len(dioxy) == 1, f"Expected one alkylenedioxy entry, got {subs}"
    assert dioxy[0]["detail"] == expected_detail
    assert dioxy[0]["qualifying"] is True


@pytest.mark.parametrize("smiles", SHOULD_REJECT)
def test_non_alkylenedioxy_fused_rings_rejected(smiles):
    results = check_smiles(smiles)
    r = _phen_result(results)
    assert r.matched is False, (
        f"Expected No match for {smiles}, got matched={r.matched}"
    )


def test_edma_reports_ethylenedioxy():
    mol = Chem.MolFromSmiles("CNC(C)Cc1ccc2c(c1)OCCO2")
    subs = analyze_ring_substituents(mol)
    details = [s["detail"] for s in subs if s["type"] == "alkylenedioxy"]
    assert details == ["ethylenedioxy"]


def test_mdma_reports_methylenedioxy():
    mol = Chem.MolFromSmiles("CNC(C)Cc1ccc2OCOc2c1")
    subs = analyze_ring_substituents(mol)
    details = [s["detail"] for s in subs if s["type"] == "alkylenedioxy"]
    assert details == ["methylenedioxy"]


def test_thio_bridge_rejection_reason_is_clear():
    results = check_smiles("NC(C)CC1=C(OC)C=C(SCO2)C2=C1")
    r = _phen_result(results)
    assert r.matched is False
    joined = " ".join(r.rejection_reasons).lower()
    assert "fused" in joined
    assert "alkylenedioxy" in joined
    assert "s–ch2–o" not in joined
    assert "s-ch2-o" not in joined


def test_hydroxymethyl_bridge_is_not_alkylenedioxy():
    smiles = "CC(N)Cc1ccc2c(c1)OC(CO)O2"
    mol = Chem.MolFromSmiles(smiles)
    subs = analyze_ring_substituents(mol)
    assert not any(s["type"] == "alkylenedioxy" for s in subs)

    r = _phen_result(check_smiles(smiles))
    assert r.matched is False
    assert any("fused" in reason.lower() for reason in r.rejection_reasons)


def test_ethyl_bridge_is_substituted_alkylenedioxy():
    smiles = "CC(N)Cc1ccc2c(c1)OC(CC)O2"
    mol = Chem.MolFromSmiles(smiles)
    subs = analyze_ring_substituents(mol)
    dioxy = [s for s in subs if s["type"] == "alkylenedioxy"]
    assert len(dioxy) == 1
    assert dioxy[0]["detail"] == "alkylenedioxy (substituted)"

    r = _phen_result(check_smiles(smiles))
    assert r.matched is True
