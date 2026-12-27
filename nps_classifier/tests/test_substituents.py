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
