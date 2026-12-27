"""
tests.test_input_checks — free-base and deuterium input warnings.
"""

from rdkit import Chem

from engine.input_checks import (
    DEUTERIUM_WARNING,
    FREE_BASE_WARNING,
    collect_input_warnings,
)
from engine.matching import check_smiles


def _warnings(smiles: str) -> list[str]:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, smiles
    return collect_input_warnings(mol)


def test_2cb_free_base_no_warning():
    assert _warnings("NCCc1cc(OC)c(Br)cc1OC") == []


def test_2cb_with_hcl_fragment_warns():
    warnings = _warnings("NCCc1cc(OC)c(Br)cc1OC.Cl")
    assert FREE_BASE_WARNING in warnings


def test_2cb_hydrochloride_salt_warns():
    warnings = _warnings("[NH3+]CCc1cc(OC)c(Br)cc1OC.[Cl-]")
    assert FREE_BASE_WARNING in warnings


def test_protonated_2cb_warns():
    warnings = _warnings("[NH3+]CCc1cc(OC)c(Br)cc1OC")
    assert FREE_BASE_WARNING in warnings


def test_nitro_2cn_does_not_warn():
    warnings = _warnings("COc1cc([N+](=O)[O-])c(OC)cc1CCN")
    assert FREE_BASE_WARNING not in warnings
    assert warnings == []


def test_deuterated_4d_advisory():
    warnings = _warnings("[2H]C([2H])([2H])c1c(OC)cc(CCN)cc1OC")
    assert DEUTERIUM_WARNING in warnings
    assert FREE_BASE_WARNING not in warnings


def test_classification_still_runs_for_salt():
    """A salt warning must not suppress the classification result."""
    results = check_smiles("NCCc1cc(OC)c(Br)cc1OC.Cl")
    assert results
    r = next(x for x in results if x.class_name == "phenethylamines")
    assert r.matched is True
