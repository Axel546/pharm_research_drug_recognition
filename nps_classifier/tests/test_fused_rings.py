"""
tests.test_fused_rings — targeted tests for the fused-ring fix.

Validates that compounds with non-alkylenedioxy fused rings are correctly
rejected by the classifier, while MDMA-style alkylenedioxy compounds and
simple ring-substituted phenethylamines continue to match.

These test cases correspond to PiHKAL compound numbers:
#28 (2C-G-3), #29 (2C-G-4), #30 (2C-G-5), #31 (2C-G-N),
#79 (F-2), #80 (F-22), #82 (G-3), #83 (G-4), #84 (G-5), #86 (G-N).
#85 is GANESHA, which is not a fused-ring compound.
"""

import pytest

from engine.matching import check_smiles
from engine.models import MatchResult


def _phen_result(results: list[MatchResult]) -> MatchResult:
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


# ---------------------------------------------------------------------------
# Fused-ring compounds — should NOT match
# ---------------------------------------------------------------------------

FUSED_RING_NO_MATCH = [
    # 2C-G series (phenethylamines with fused carbocyclic rings)
    pytest.param(
        "COc1cc(CCN)c(OC)c2c1CCC2", False,
        id="#28 2C-G-3 — indane (fused cyclopentane)",
    ),
    pytest.param(
        "COc1cc(CCN)c(OC)c2c1CCCC2", False,
        id="#29 2C-G-4 — tetralin (fused cyclohexane)",
    ),
    pytest.param(
        "NCCc1cc(OC)c2c(c1OC)CC1CC2C1", False,
        id="#30 2C-G-5 — norbornane fused ring",
    ),

    # F-series (dihydrobenzofuran compounds)
    pytest.param(
        "CC(N)Cc1cc(OC)c2c(c1)OCC2", False,
        id="#79 F-2 — dihydrobenzofuran",
    ),
    pytest.param(
        "CC(N)Cc1cc(OC)c2c(c1)OC(C)(C)C2", False,
        id="#80 F-22 — dimethyl-dihydrobenzofuran",
    ),

    # G-series (amphetamine versions of 2C-G)
    pytest.param(
        "COc1cc(CC(C)N)c(OC)c2c1CCC2", False,
        id="#82 G-3 — indane amphetamine",
    ),
    pytest.param(
        "COc1cc(CC(C)N)c(OC)c2c1CCCC2", False,
        id="#83 G-4 — tetralin amphetamine",
    ),
    pytest.param(
        "NC(C)Cc1cc(OC)c2c(c1OC)CC1CC2C1", False,
        id="#84 G-5 — norbornane amphetamine",
    ),
]


# ---------------------------------------------------------------------------
# Compounds that SHOULD still match
# ---------------------------------------------------------------------------

SHOULD_STILL_MATCH = [
    pytest.param(
        "CNC(C)Cc1ccc2OCOc2c1", True,
        id="MDMA — alkylenedioxy IS permitted",
    ),
    pytest.param(
        "NCCc1cc(OC)c(Br)cc1OC", True,
        id="2C-B — halide + alkoxy",
    ),
    pytest.param(
        "CC(N)Cc1cc(OC)c(C)cc1OC", True,
        id="DOM — alkyl + alkoxy",
    ),
    pytest.param(
        "COc1cc(CCN)cc(OC)c1OC", True,
        id="mescaline — triple alkoxy",
    ),
    pytest.param(
        "NC(C)Cc1ccc(OC)cc1", True,
        id="PMA — single alkoxy",
    ),
    pytest.param(
        "NC(C)Cc1ccc(F)cc1", True,
        id="4-fluoroamphetamine — halide",
    ),
]


@pytest.mark.parametrize("smiles,should_match", FUSED_RING_NO_MATCH)
def test_fused_ring_rejected(smiles, should_match):
    results = check_smiles(smiles)
    r = _phen_result(results)
    assert r.matched is should_match, (
        f"Expected matched={should_match}, got {r.matched}. "
        f"Rejection reasons: {r.rejection_reasons}"
    )


@pytest.mark.parametrize("smiles,should_match", SHOULD_STILL_MATCH)
def test_non_fused_still_match(smiles, should_match):
    results = check_smiles(smiles)
    r = _phen_result(results)
    assert r.matched is should_match, (
        f"Expected matched={should_match}, got {r.matched}. "
        f"Rejection reasons: {r.rejection_reasons}"
    )


class TestFusedRingSubstituents:
    """Verify that fused ring junctions are classified correctly in the
    substituent analysis (as 'fused_ring', not 'alkyl')."""

    def test_tetralin_junction_is_fused_ring(self):
        """2C-G-4 ring junction should be classified as fused_ring."""
        from rdkit import Chem
        from engine.substituents import analyze_ring_substituents

        mol = Chem.MolFromSmiles("COc1cc(CCN)c(OC)c2c1CCCC2")
        subs = analyze_ring_substituents(mol)
        types = {s["type"] for s in subs}
        assert "fused_ring" in types, f"Expected 'fused_ring' in types, got {types}"
        assert "alkyl" not in types, f"Junction should NOT be classified as alkyl"

    def test_mdma_no_fused_ring_type(self):
        """MDMA should have alkylenedioxy, never fused_ring."""
        from rdkit import Chem
        from engine.substituents import analyze_ring_substituents

        mol = Chem.MolFromSmiles("CNC(C)Cc1ccc2OCOc2c1")
        subs = analyze_ring_substituents(mol)
        types = {s["type"] for s in subs}
        assert "fused_ring" not in types
        assert "alkylenedioxy" in types
