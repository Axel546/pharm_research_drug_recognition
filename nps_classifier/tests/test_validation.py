"""
tests.test_validation — tests for post-match legislative validation.

Validates the four additional constraints added by engine.validation:
  Fix 1 — only qualifying ring substituents trigger the generic clause
  Fix 2 — alpha-carbon substituent limited to methyl or ethyl
  Fix 3 — nitrogen substituent must be pure alkyl
  Fix 4 — no non-alkylenedioxy fused rings on the phenyl ring
"""

import pytest

from engine.matching import check_smiles
from engine.models import MatchResult


# ---------------------------------------------------------------------------
# Helper
# ---------------------------------------------------------------------------

def _phen_result(results: list[MatchResult]) -> MatchResult:
    """Extract the phenethylamines result from a results list."""
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


# ---------------------------------------------------------------------------
# Fix 1 — Qualifying ring substituents
# ---------------------------------------------------------------------------

class TestQualifyingSubstituents:
    """Molecules must have at least one qualifying ring substituent
    (alkyl, alkoxy, alkylenedioxy, or halide) to match the generic
    phenethylamine clause.  Non-qualifying substituents alone — hydroxyl,
    fused ring junctions — do not trigger the clause."""

    @pytest.mark.parametrize("smiles,should_match", [
        pytest.param(
            "CNC(C)Cc1ccc2OCOc2c1", True,
            id="MDMA — alkylenedioxy is qualifying",
        ),
        pytest.param(
            "NCCc1ccc2ccccc2c1", False,
            id="2-naphthylethylamine — fused ring not univalent",
        ),
        pytest.param(
            "NCCc1ccc(O)cc1", False,
            id="tyramine — hydroxyl is non-qualifying",
        ),
        pytest.param(
            "NCCc1ccc(O)c(O)c1", False,
            id="dopamine — hydroxyl is non-qualifying",
        ),
    ])
    def test_qualifying_substituents(self, smiles, should_match):
        results = check_smiles(smiles)
        r = _phen_result(results)
        assert r.matched is should_match


# ---------------------------------------------------------------------------
# Fix 2 — Alpha-carbon substituent length
# ---------------------------------------------------------------------------

class TestAlphaCarbon:
    """The Act's six parent backbones allow only alpha-methyl (1 C) or
    alpha-ethyl (2 C).  Propyl or longer chains at the alpha position
    are not controlled."""

    @pytest.mark.parametrize("smiles,should_match", [
        pytest.param(
            "NC(C)Cc1ccc(OC)cc1", True,
            id="PMA — alpha-methyl",
        ),
        pytest.param(
            "NC(CC)Cc1ccc(OC)cc1", True,
            id="alpha-ethyl 4-methoxy",
        ),
        pytest.param(
            "NC(CCC)Cc1ccc(OC)cc1", False,
            id="alpha-propyl 4-methoxy",
        ),
        pytest.param(
            "NC(CCCC)Cc1ccc(OC)cc1", False,
            id="alpha-butyl 4-methoxy",
        ),
        pytest.param(
            "NCCc1ccc(OC)cc1", True,
            id="no alpha sub 4-methoxy — H2 no check needed",
        ),
    ])
    def test_alpha_carbon(self, smiles, should_match):
        results = check_smiles(smiles)
        r = _phen_result(results)
        assert r.matched is should_match


# ---------------------------------------------------------------------------
# Fix 3 — Nitrogen substituent must be alkyl
# ---------------------------------------------------------------------------

class TestNitrogen:
    """The Act says "N-alkyl" — one pure alkyl group on the nitrogen.
    N-benzyl (like NBOMe compounds), N-acyl, and other non-alkyl
    substituents are not controlled under the phenethylamine clause."""

    @pytest.mark.parametrize("smiles,should_match", [
        pytest.param(
            "CNCCc1ccc(OC)cc1", True,
            id="N-methyl 4-methoxy",
        ),
        pytest.param(
            "CCNCCc1ccc(OC)cc1", True,
            id="N-ethyl 4-methoxy",
        ),
        pytest.param(
            "c1ccc(CNCCc2ccc(OC)cc2)cc1", False,
            id="N-benzyl 4-methoxy",
        ),
        pytest.param(
            "COc1cc(CCNCc2ccccc2OC)c(OC)cc1I", False,
            id="25I-NBOMe — N-(2-methoxybenzyl) not pure alkyl",
        ),
        pytest.param(
            "CC(C)NC(C)Cc1ccc2c(c1)OCO2", True,
            id="MDIP — N-isopropyl is valid branched alkyl",
        ),
        pytest.param(
            "CC(Cc1ccc2c(c1)OCO2)NCC1CC1", False,
            id="MDCPM — N-cyclopropylmethyl has ring carbons",
        ),
        pytest.param(
            "CN(C)CCc1ccc(OC)cc1", False,
            id="N,N-dimethyl 4-methoxy — already caught by SMARTS",
        ),
    ])
    def test_nitrogen(self, smiles, should_match):
        results = check_smiles(smiles)
        r = _phen_result(results)
        assert r.matched is should_match


# ---------------------------------------------------------------------------
# Rejection reasons
# ---------------------------------------------------------------------------

class TestRejectionReasons:
    """Rejected molecules should carry human-readable rejection_reasons;
    matched molecules should have an empty list."""

    def test_rejected_molecule_has_reasons(self):
        results = check_smiles("NCCc1ccc(O)cc1")  # tyramine
        r = _phen_result(results)
        assert r.matched is False
        assert len(r.rejection_reasons) > 0

    def test_matched_molecule_has_no_reasons(self):
        results = check_smiles("CNC(C)Cc1ccc2OCOc2c1")  # MDMA
        r = _phen_result(results)
        assert r.matched is True
        assert r.rejection_reasons == []

    def test_alpha_propyl_reason_mentions_carbons(self):
        results = check_smiles("NC(CCC)Cc1ccc(OC)cc1")
        r = _phen_result(results)
        assert r.matched is False
        assert any("3 carbons" in reason for reason in r.rejection_reasons)

    def test_nbome_reason_mentions_nitrogen(self):
        results = check_smiles("COc1cc(CCNCc2ccccc2OC)c(OC)cc1I")
        r = _phen_result(results)
        assert r.matched is False
        assert any("itrogen" in reason for reason in r.rejection_reasons)

    def test_fused_ring_reason_mentions_bivalent(self):
        # 2C-G-4: tetralin + 2,5-dimethoxy
        results = check_smiles("COc1cc(CCN)c(OC)c2c1CCCC2")
        r = _phen_result(results)
        assert r.matched is False
        assert any("fused" in reason.lower() for reason in r.rejection_reasons)


# ---------------------------------------------------------------------------
# Fix 4 — No non-alkylenedioxy fused rings
# ---------------------------------------------------------------------------

class TestFusedRings:
    """The Act requires *univalent* ring substitution.  Fused rings bond at
    two ring positions (bivalent) and fall outside the generic clause,
    except for alkylenedioxy bridges which the Act explicitly includes."""

    @pytest.mark.parametrize("smiles,should_match", [
        pytest.param(
            "CNC(C)Cc1ccc2OCOc2c1", True,
            id="MDMA — alkylenedioxy fused ring IS permitted",
        ),
        pytest.param(
            "COc1cc(CCN)c(OC)c2c1CCC2", False,
            id="2C-G-3 — indane (fused cyclopentane) not permitted",
        ),
        pytest.param(
            "COc1cc(CCN)c(OC)c2c1CCCC2", False,
            id="2C-G-4 — tetralin (fused cyclohexane) not permitted",
        ),
        pytest.param(
            "CC(N)Cc1cc(OC)c2c(c1)OCC2", False,
            id="F-2 — dihydrobenzofuran not permitted",
        ),
        pytest.param(
            "CC(N)Cc1cc(OC)c2c(c1)OC(C)(C)C2", False,
            id="F-22 — dimethyl-dihydrobenzofuran not permitted",
        ),
        pytest.param(
            "COc1cc(CC(C)N)c(OC)c2c1CCC2", False,
            id="G-3 — indane amphetamine not permitted",
        ),
        pytest.param(
            "COc1cc(CC(C)N)c(OC)c2c1CCCC2", False,
            id="G-4 — tetralin amphetamine not permitted",
        ),
    ])
    def test_fused_rings(self, smiles, should_match):
        results = check_smiles(smiles)
        r = _phen_result(results)
        assert r.matched is should_match
