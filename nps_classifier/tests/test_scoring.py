"""
tests.test_scoring — reference-structure identity and similarity scoring.

Each stored reference must be the correct positional isomer, and an
independently written SMILES of the same compound must score exactly 1.0.
"""

import pytest
from rdkit import Chem

from engine.matching import check_smiles
from engine.models import MatchResult
from engine.scoring import REFERENCE_MOLECULES, compute_tanimoto
from engine.substituents import find_chain_attachment, get_ring_position


def _phen_result(results: list[MatchResult]) -> MatchResult:
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


def _ref_by_name(name: str) -> dict[str, str]:
    for ref in REFERENCE_MOLECULES["phenethylamines"]:
        if ref["name"] == name:
            return ref
    raise KeyError(name)


# Independently written SMILES — deliberately different from the stored strings.
IDENTITY_CASES = [
    ("2C-B", "COc1cc(CCN)c(OC)cc1Br"),
    ("2C-I", "COc1cc(CCN)c(OC)cc1I"),
    ("DOB", "COc1cc(CC(C)N)c(OC)cc1Br"),
    ("DOM", "COc1cc(CC(C)N)c(OC)cc1C"),
    ("mescaline", "COc1cc(CCN)cc(OC)c1OC"),
    ("PMA", "COc1ccc(CC(C)N)cc1"),
    ("MDMA", "CNC(C)Cc1ccc2c(c1)OCO2"),
    ("4-fluoroamphetamine", "CC(N)Cc1ccc(F)cc1"),
    ("25I-NBOMe", "COc1ccccc1CNCCc1cc(OC)c(I)cc1OC"),
]


@pytest.mark.parametrize("name,test_smiles", IDENTITY_CASES)
def test_reference_scores_exactly_one(name, test_smiles):
    """Each reference compound scores 1.0 against its own stored entry."""
    mol = Chem.MolFromSmiles(test_smiles)
    assert mol is not None
    ref = _ref_by_name(name)
    score = compute_tanimoto(mol, ref["smiles"])
    assert score == 1.0, f"{name} scored {score} against its reference"


@pytest.mark.parametrize("name,test_smiles", IDENTITY_CASES)
def test_pipeline_similarity_exactly_one(name, test_smiles):
    """Entering a reference compound reports similarity 1.0 and that name."""
    results = check_smiles(test_smiles)
    r = _phen_result(results)
    assert r.similarity_score == 1.0
    assert r.closest_reference == name


def _methoxy_ring_positions(mol: Chem.Mol, chain_idx: int) -> list[tuple[int, str]]:
    """Return (ring_atom_idx, position) for each methoxy on the target ring."""
    found: list[tuple[int, str]] = []
    ring_atoms = set()
    for ring in mol.GetRingInfo().AtomRings():
        if chain_idx in ring and len(ring) == 6:
            ring_atoms = set(ring)
            break
    for idx in ring_atoms:
        atom = mol.GetAtomWithIdx(idx)
        for nbr in atom.GetNeighbors():
            if nbr.GetAtomicNum() != 8:
                continue
            # Methoxy: oxygen bonded to the ring carbon and to one methyl carbon.
            oxygen_nbrs = [
                n for n in nbr.GetNeighbors() if n.GetIdx() != idx
            ]
            if (
                len(oxygen_nbrs) == 1
                and oxygen_nbrs[0].GetAtomicNum() == 6
                and oxygen_nbrs[0].GetTotalNumHs() == 3
            ):
                found.append((idx, get_ring_position(mol, idx, chain_idx)))
    return found


def _para_substituent_atomic_nums(mol: Chem.Mol, chain_idx: int) -> set[int]:
    """Atomic numbers of non-H substituents at the para ring carbon."""
    nums: set[int] = set()
    for ring in mol.GetRingInfo().AtomRings():
        if chain_idx not in ring or len(ring) != 6:
            continue
        for idx in ring:
            if idx == chain_idx:
                continue
            if get_ring_position(mol, idx, chain_idx) != "para":
                continue
            atom = mol.GetAtomWithIdx(idx)
            for nbr in atom.GetNeighbors():
                if nbr.GetIdx() in ring:
                    continue
                if nbr.GetAtomicNum() == 1:
                    continue
                nums.add(nbr.GetAtomicNum())
                # Methyl: carbon with 3 H
                if nbr.GetAtomicNum() == 6 and nbr.GetTotalNumHs() == 3:
                    nums.add(6)
    return nums


def _are_opposite_sides(mol: Chem.Mol, idx_a: int, idx_b: int, chain_idx: int) -> bool:
    """True if two ring atoms sit on opposite sides of the chain axis.

    On a benzene ring, positions 2 and 5 (ortho + meta) are opposite;
    positions 2 and 3 (both adjacent-ish on the same side) are not.
    The two ring paths from chain to the far side distinguish them:
    opposite-side substituents are reached by walking different directions
    and the shorter path between them does not stay on one side only.
    """
    # Neighbours of the chain carbon in the ring define the two sides.
    chain = mol.GetAtomWithIdx(chain_idx)
    ring_nbrs = [
        n.GetIdx() for n in chain.GetNeighbors()
        if n.GetIsAromatic() and n.GetAtomicNum() == 6
    ]
    assert len(ring_nbrs) == 2

    def side_of(target: int) -> int | None:
        for side_start in ring_nbrs:
            path = Chem.GetShortestPath(mol, chain_idx, target)
            if side_start in path:
                return side_start
        return None

    side_a = side_of(idx_a)
    side_b = side_of(idx_b)
    return side_a is not None and side_b is not None and side_a != side_b


POSITION_CASES = [
    pytest.param("2C-B", {35}, id="2C-B — Br para, OMe ortho+meta opposite"),
    pytest.param("2C-I", {53}, id="2C-I — I para, OMe ortho+meta opposite"),
    pytest.param("DOB", {35}, id="DOB — Br para, OMe ortho+meta opposite"),
    pytest.param("DOM", {6}, id="DOM — methyl para, OMe ortho+meta opposite"),
    pytest.param("25I-NBOMe", {53}, id="25I-NBOMe — I para, OMe ortho+meta opposite"),
]


@pytest.mark.parametrize("name,para_atomic_nums", POSITION_CASES)
def test_dimethoxy_reference_positions(name, para_atomic_nums):
    """Stored 2,5-dimethoxy-4-X references have the correct ring pattern.

    Relative to the side chain there must be one methoxy ortho and one
    methoxy meta on opposite sides of the ring, with the halogen or
    methyl para.  This is the check that would have caught the original
    wrong-isomer SMILES.
    """
    ref = _ref_by_name(name)
    mol = Chem.MolFromSmiles(ref["smiles"])
    assert mol is not None

    chain_idx = find_chain_attachment(mol)
    assert chain_idx is not None, f"{name}: no phenethylamine chain found"

    methoxy = _methoxy_ring_positions(mol, chain_idx)
    assert len(methoxy) == 2, f"{name}: expected 2 methoxy groups, got {methoxy}"

    positions = sorted(pos for _, pos in methoxy)
    assert positions == ["meta", "ortho"], (
        f"{name}: methoxy positions {positions}, expected one ortho and one meta"
    )
    assert _are_opposite_sides(mol, methoxy[0][0], methoxy[1][0], chain_idx), (
        f"{name}: the two methoxy groups are not on opposite sides of the ring"
    )

    para_nums = _para_substituent_atomic_nums(mol, chain_idx)
    assert para_nums & para_atomic_nums, (
        f"{name}: para substituent atomic numbers {para_nums}, "
        f"expected one of {para_atomic_nums}"
    )


def test_exactly_nine_references():
    refs = REFERENCE_MOLECULES["phenethylamines"]
    assert len(refs) == 9
    names = [r["name"] for r in refs]
    assert names == [
        "MDMA",
        "4-fluoroamphetamine",
        "2C-B",
        "mescaline",
        "DOB",
        "DOM",
        "PMA",
        "25I-NBOMe",
        "2C-I",
    ]
    for ref in refs:
        assert "name" in ref and "smiles" in ref
        assert Chem.MolFromSmiles(ref["smiles"]) is not None
