"""Deuterium is treated as hydrogen for classification."""

from rdkit import Chem

from engine.input_checks import DEUTERIUM_WARNING, collect_input_warnings_from_smiles
from engine.matching import check_smiles, mol_for_classification
from engine.models import MatchResult
from engine.substituents import analyze_ring_substituents


def _phen_result(results: list[MatchResult]) -> MatchResult:
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


def test_working_copy_turns_deuterium_into_implicit_hydrogen():
    mol = Chem.MolFromSmiles("[2H]C([2H])([2H])NC(C)Cc1ccc2c(c1)OCO2")
    work = mol_for_classification(mol)
    assert all(atom.GetAtomicNum() != 1 for atom in work.GetAtoms())
    assert Chem.MolToSmiles(work, isomericSmiles=False) == Chem.MolToSmiles(
        Chem.MolFromSmiles("CNC(C)Cc1ccc2c(c1)OCO2"),
        isomericSmiles=False,
    )
    assert any(
        atom.GetAtomicNum() == 1 and atom.GetIsotope() == 2 for atom in mol.GetAtoms()
    )


def test_working_copy_keeps_stereochemistry():
    mol = Chem.MolFromSmiles("C[C@@H](N)Cc1cc(OC)c(Br)cc1OC")
    work = mol_for_classification(mol)
    assert Chem.MolToSmiles(work, isomericSmiles=True) == Chem.MolToSmiles(
        mol, isomericSmiles=True
    )


def test_mdma_d3_matches_parent():
    smiles = "[2H]C([2H])([2H])NC(C)Cc1ccc2c(c1)OCO2"
    r = _phen_result(check_smiles(smiles))
    assert r.matched is True
    assert r.excluded is False
    assert r.similarity_score == 1.0
    assert r.closest_reference == "MDMA"
    assert DEUTERIUM_WARNING in collect_input_warnings_from_smiles(smiles)


def test_dom_alpha_cd3_matches_parent():
    smiles = "[2H]C([2H])([2H])C(N)Cc1cc(OC)c(C)cc1OC"
    r = _phen_result(check_smiles(smiles))
    assert r.matched is True
    assert r.similarity_score == 1.0
    assert r.closest_reference == "DOM"
    assert DEUTERIUM_WARNING in collect_input_warnings_from_smiles(smiles)


def test_pma_d3_methoxy_is_qualifying_alkoxy():
    smiles = "CC(N)Cc1ccc(OC([2H])([2H])[2H])cc1"
    r = _phen_result(check_smiles(smiles))
    assert r.matched is True
    para = next(s for s in r.ring_substituents if s["position"] == "para")
    assert para["detail"] == "alkoxy"
    assert para["qualifying"] is True
    assert r.similarity_score == 1.0
    assert r.closest_reference == "PMA"


def test_4d_matches_desoxy_similarity_and_alkyl_label():
    four_d = _phen_result(check_smiles("[2H]C([2H])([2H])c1c(OC)cc(CCN)cc1OC"))
    desoxy = _phen_result(check_smiles("COc1cc(CCN)cc(OC)c1C"))
    assert four_d.matched is True
    para = next(s for s in four_d.ring_substituents if s["position"] == "para")
    assert para["detail"] == "alkyl"
    assert para["qualifying"] is True
    assert four_d.similarity_score == desoxy.similarity_score
    assert four_d.closest_reference == desoxy.closest_reference


def test_beta_d_matches_mescaline():
    r = _phen_result(check_smiles("NCC([2H])([2H])C1=CC(OC)=C(OC)C(OC)=C1"))
    assert r.matched is True
    assert r.similarity_score == 1.0
    assert r.closest_reference == "mescaline"


def test_ring_deuterated_4_fluoroamphetamine():
    smiles = "CC(N)Cc1c([2H])c([2H])c(F)c([2H])c1[2H]"
    r = _phen_result(check_smiles(smiles))
    assert r.matched is True
    details = [s["detail"] for s in r.ring_substituents]
    assert details == ["fluorine"]
    assert not any(s["detail"] == "unknown" or s["type"] == "unknown" for s in r.ring_substituents)
    mol = Chem.MolFromSmiles(smiles)
    work_subs = analyze_ring_substituents(mol_for_classification(mol))
    assert [s["detail"] for s in work_subs] == ["fluorine"]
    assert r.similarity_score == 1.0


def test_deuterated_methoxyphenamine_is_excluded():
    smiles = "[2H]C([2H])([2H])NC(C)Cc1ccccc1OC"
    r = _phen_result(check_smiles(smiles))
    assert r.excluded is True
    assert r.matched is True
    assert DEUTERIUM_WARNING in collect_input_warnings_from_smiles(smiles)


def test_non_deuterated_mdma_unchanged():
    r = _phen_result(check_smiles("CNC(C)Cc1ccc2OCOc2c1"))
    assert r.matched is True
    assert r.similarity_score == 1.0
    assert r.closest_reference == "MDMA"
    assert DEUTERIUM_WARNING not in collect_input_warnings_from_smiles(
        "CNC(C)Cc1ccc2OCOc2c1"
    )
