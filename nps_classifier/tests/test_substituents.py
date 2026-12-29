"""Tests for engine.substituents — ring substituent identification."""

import pytest
from rdkit import Chem

from engine.substituents import analyze_ring_substituents


def _subs(smiles: str) -> list[dict]:
    """Helper: parse SMILES and return substituent analysis."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Failed to parse: {smiles}"
    return analyze_ring_substituents(mol)


def _types(subs: list[dict]) -> set[str]:
    return {s["type"] for s in subs}


def _details(subs: list[dict]) -> set[str]:
    return {s["detail"] for s in subs}


# -----------------------------------------------------------------------
# MDMA — methylenedioxy (alkylenedioxy), qualifying
# -----------------------------------------------------------------------
class TestMDMA:
    SMILES = "CNC(C)Cc1ccc2OCOc2c1"

    def test_finds_alkylenedioxy(self):
        subs = _subs(self.SMILES)
        assert any(s["type"] == "alkylenedioxy" for s in subs)

    def test_methylenedioxy_detail(self):
        subs = _subs(self.SMILES)
        dioxy = [s for s in subs if s["type"] == "alkylenedioxy"]
        assert len(dioxy) == 1
        assert dioxy[0]["detail"] == "methylenedioxy"

    def test_qualifying(self):
        subs = _subs(self.SMILES)
        assert all(s["qualifying"] for s in subs)

    def test_has_valid_position(self):
        subs = _subs(self.SMILES)
        for s in subs:
            assert s["position"] in ("ortho", "meta", "para")


# -----------------------------------------------------------------------
# 2C-B — bromine + two methoxy, all qualifying
# -----------------------------------------------------------------------
class Test2CB:
    SMILES = "NCCc1cc(OC)c(Br)cc1OC"

    def test_finds_three_substituents(self):
        subs = _subs(self.SMILES)
        assert len(subs) == 3

    def test_types(self):
        subs = _subs(self.SMILES)
        types = _types(subs)
        assert "halide" in types
        assert "alkoxy" in types

    def test_bromine_detail(self):
        subs = _subs(self.SMILES)
        halides = [s for s in subs if s["type"] == "halide"]
        assert len(halides) == 1
        assert halides[0]["detail"] == "bromine"

    def test_two_alkoxy(self):
        subs = _subs(self.SMILES)
        alkoxy = [s for s in subs if s["type"] == "alkoxy"]
        assert len(alkoxy) == 2

    def test_all_qualifying(self):
        subs = _subs(self.SMILES)
        assert all(s["qualifying"] for s in subs)

    def test_positions(self):
        """True 2C-B is 4-bromo-2,5-dimethoxy: OMe ortho, Br para, OMe meta."""
        subs = _subs(self.SMILES)
        by_pos = {s["position"]: s for s in subs}
        assert set(by_pos) == {"ortho", "meta", "para"}
        alkoxy_positions = sorted(
            s["position"] for s in subs if s["type"] == "alkoxy"
        )
        assert alkoxy_positions == ["meta", "ortho"]
        bromide = next(s for s in subs if s["type"] == "halide")
        assert bromide["position"] == "para"
        assert bromide["detail"] == "bromine"


# -----------------------------------------------------------------------
# PMA — methoxy at para, qualifying
# -----------------------------------------------------------------------
class TestPMA:
    SMILES = "CC(N)Cc1ccc(OC)cc1"

    def test_finds_one_substituent(self):
        subs = _subs(self.SMILES)
        assert len(subs) == 1

    def test_alkoxy_at_para(self):
        subs = _subs(self.SMILES)
        assert subs[0]["type"] == "alkoxy"
        assert subs[0]["position"] == "para"

    def test_qualifying(self):
        subs = _subs(self.SMILES)
        assert subs[0]["qualifying"] is True


# -----------------------------------------------------------------------
# Tyramine — hydroxyl, non-qualifying
# -----------------------------------------------------------------------
class TestTyramine:
    SMILES = "NCCc1ccc(O)cc1"

    def test_finds_one_substituent(self):
        subs = _subs(self.SMILES)
        assert len(subs) == 1

    def test_hydroxyl(self):
        subs = _subs(self.SMILES)
        assert subs[0]["type"] == "hydroxyl"
        assert subs[0]["detail"] == "hydroxyl"

    def test_not_qualifying(self):
        subs = _subs(self.SMILES)
        assert subs[0]["qualifying"] is False

    def test_para_position(self):
        subs = _subs(self.SMILES)
        assert subs[0]["position"] == "para"


# -----------------------------------------------------------------------
# 4-nitroamphetamine — nitro, non-qualifying
# -----------------------------------------------------------------------
class TestNitroamphetamine:
    SMILES = "NC(C)Cc1ccc([N+](=O)[O-])cc1"

    def test_finds_one_substituent(self):
        subs = _subs(self.SMILES)
        assert len(subs) == 1

    def test_nitro(self):
        subs = _subs(self.SMILES)
        assert subs[0]["type"] == "nitro"
        assert subs[0]["detail"] == "nitro"

    def test_not_qualifying(self):
        subs = _subs(self.SMILES)
        assert subs[0]["qualifying"] is False

    def test_para_position(self):
        subs = _subs(self.SMILES)
        assert subs[0]["position"] == "para"


# -----------------------------------------------------------------------
# DOB — bromine + two methoxy, all qualifying
# -----------------------------------------------------------------------
class TestDOB:
    SMILES = "CC(N)Cc1cc(OC)c(Br)cc1OC"

    def test_finds_three_substituents(self):
        subs = _subs(self.SMILES)
        assert len(subs) == 3

    def test_types(self):
        subs = _subs(self.SMILES)
        types = _types(subs)
        assert "halide" in types
        assert "alkoxy" in types

    def test_bromine_detail(self):
        subs = _subs(self.SMILES)
        halides = [s for s in subs if s["type"] == "halide"]
        assert len(halides) == 1
        assert halides[0]["detail"] == "bromine"

    def test_two_alkoxy(self):
        subs = _subs(self.SMILES)
        alkoxy = [s for s in subs if s["type"] == "alkoxy"]
        assert len(alkoxy) == 2

    def test_all_qualifying(self):
        subs = _subs(self.SMILES)
        assert all(s["qualifying"] for s in subs)

    def test_positions(self):
        """True DOB is 4-bromo-2,5-dimethoxy: OMe ortho, Br para, OMe meta."""
        subs = _subs(self.SMILES)
        by_pos = {s["position"]: s for s in subs}
        assert set(by_pos) == {"ortho", "meta", "para"}
        alkoxy_positions = sorted(
            s["position"] for s in subs if s["type"] == "alkoxy"
        )
        assert alkoxy_positions == ["meta", "ortho"]
        bromide = next(s for s in subs if s["type"] == "halide")
        assert bromide["position"] == "para"
        assert bromide["detail"] == "bromine"


# -----------------------------------------------------------------------
# Edge: molecule with no phenethylamine chain → empty list
# -----------------------------------------------------------------------
class TestNoChain:
    def test_caffeine_empty(self):
        subs = _subs("Cn1c(=O)c2c(ncn2C)n(C)c1=O")
        assert subs == []

    def test_empty_for_unsubstituted_backbone(self):
        """Plain amphetamine has no ring substituents."""
        subs = _subs("NC(C)Cc1ccccc1")
        assert subs == []


def _phen_result(smiles: str):
    from engine.matching import check_smiles

    results = check_smiles(smiles)
    return next(r for r in results if r.class_name == "phenethylamines")


def _detail_for(smiles: str, detail: str) -> dict:
    matches = [s for s in _subs(smiles) if s["detail"] == detail]
    assert matches, f"Expected detail {detail!r} in {_subs(smiles)}"
    return matches[0]


# -----------------------------------------------------------------------
# Pure alkyl and alkoxy still qualify
# -----------------------------------------------------------------------
class TestPureAlkylAndAlkoxy:
    def test_2c_o_4_isopropoxy_qualifies(self):
        smiles = "COc1cc(OC(C)C)c(OC)cc1CCN"
        r = _phen_result(smiles)
        assert r.matched is True
        para = next(s for s in _subs(smiles) if s["position"] == "para")
        assert para["detail"] == "alkoxy"
        assert para["qualifying"] is True

    def test_4_isopropoxyamphetamine_matches(self):
        r = _phen_result("CC(N)Cc1ccc(OC(C)C)cc1")
        assert r.matched is True

    def test_4_tert_butylamphetamine_matches(self):
        r = _phen_result("CC(N)Cc1ccc(C(C)(C)C)cc1")
        assert r.matched is True

    def test_4_propylamphetamine_matches(self):
        r = _phen_result("CCCc1ccc(CC(C)N)cc1")
        assert r.matched is True


# -----------------------------------------------------------------------
# Methoxy still qualifies; the other group is named and non-qualifying
# -----------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles,expected_label",
    [
        pytest.param(
            "C=CCOc1c(OC)cc(CCN)cc1OC",
            "alkenyloxy",
            id="AL",
        ),
        pytest.param(
            "COc1cc(CC(C)N)cc(OC)c1OCc1ccccc1",
            "arylalkoxy",
            id="3C-BZ",
        ),
        pytest.param(
            "COc1cc(CCN)cc(OC)c1OCC1CC1",
            "cycloalkylalkoxy",
            id="CPM",
        ),
        pytest.param(
            "C#CCOc1c(OC)cc(CCN)cc1OC",
            "alkynyloxy",
            id="PROPYNYL",
        ),
        pytest.param(
            "NC(C)CC1=C(OC)C=C(CCF)C(OC)=C1",
            "haloalkyl",
            id="DOEF",
        ),
        pytest.param(
            "COc1cc(CCN)cc(OC)c1OCCc1ccccc1",
            "arylalkoxy",
            id="PE",
        ),
    ],
)
def test_named_group_with_methoxy_still_matches(smiles, expected_label):
    r = _phen_result(smiles)
    assert r.matched is True, r.rejection_reasons
    named = _detail_for(smiles, expected_label)
    assert named["qualifying"] is False
    assert any(s["detail"] == "alkoxy" and s["qualifying"] for s in _subs(smiles))


# -----------------------------------------------------------------------
# Only impure ring substituent → No match, named group
# -----------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles,expected_label",
    [
        pytest.param(
            "CC(N)Cc1ccc(OCc2ccccc2)cc1",
            "arylalkoxy",
            id="4-benzyloxyamphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(Oc2ccccc2)cc1",
            "aryloxy",
            id="4-phenoxyamphetamine",
        ),
        pytest.param(
            "C=CCOc1ccc(CC(C)N)cc1",
            "alkenyloxy",
            id="4-allyloxyamphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(OCCF)cc1",
            "haloalkoxy",
            id="4-(2-fluoroethoxy)amphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(OC(F)(F)F)cc1",
            "haloalkoxy",
            id="4-(trifluoromethoxy)amphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(CCF)cc1",
            "haloalkyl",
            id="4-(2-fluoroethyl)amphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(Cc2ccccc2)cc1",
            "arylalkyl",
            id="4-benzylamphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(C2CC2)cc1",
            "cycloalkyl",
            id="4-cyclopropylamphetamine",
        ),
        pytest.param(
            "CC(N)Cc1ccc(-c2ccccc2)cc1",
            "aryl",
            id="4-phenylamphetamine",
        ),
    ],
)
def test_impure_only_substituent_is_no_match(smiles, expected_label):
    r = _phen_result(smiles)
    assert r.matched is False
    named = _detail_for(smiles, expected_label)
    assert named["qualifying"] is False
    assert named["detail"] != "fused ring"


class TestTrueFusionJunctions:
    def test_2c_g_3_is_fused_ring(self):
        subs = _subs("COc1cc(CCN)c(OC)c2c1CCC2")
        assert any(s["detail"] == "fused ring" for s in subs)

    def test_2c_g_n_is_fused_ring(self):
        subs = _subs("NCCc1cc(OC)c2c(c1OC)cccc2")
        assert any(s["detail"] == "fused ring" for s in subs)
