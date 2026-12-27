"""
engine.input_checks — advisory warnings for parsed input structures.

The classifier is designed for neutral free-base structures.  These checks
do not change the match verdict; they only produce warnings that the web
view and validation scripts can display.
"""

from __future__ import annotations

from rdkit import Chem


DEUTERIUM_WARNING = (
    "This compound contains deuterium. The structure may fall "
    "within legislative control but confirm with the relevant "
    "authority as to whether or not the presence of deuterium "
    "beyond natural isotopic abundance excludes it from control."
)

FREE_BASE_WARNING = (
    "This structure appears to be a salt or a charged (protonated) form. "
    "The app is designed for the neutral free base without counter-ions "
    "(e.g. enter 2C-B rather than 2C-B hydrochloride). Results for salts "
    "or protonated forms may be incorrect — please re-enter the structure "
    "as the free base."
)

_AMMONIUM_QUERY = Chem.MolFromSmarts("[NX4+]")


def _has_deuterium(mol: Chem.Mol) -> bool:
    """True if any hydrogen atom carries isotope label 2."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1 and atom.GetIsotope() == 2:
            return True
    return False


def _needs_free_base_warning(mol: Chem.Mol) -> bool:
    """True for salts, multi-fragment inputs, or charged/protonated forms.

    A nitro group has net charge 0 and no ammonium nitrogen, so it does
    not trigger this warning.
    """
    if len(Chem.GetMolFrags(mol)) > 1:
        return True
    if Chem.GetFormalCharge(mol) != 0:
        return True
    if _AMMONIUM_QUERY is not None and mol.HasSubstructMatch(_AMMONIUM_QUERY):
        return True
    return False


def collect_input_warnings(mol: Chem.Mol) -> list[str]:
    """Return advisory warnings for *mol*.  Does not alter classification."""
    warnings: list[str] = []
    if _needs_free_base_warning(mol):
        warnings.append(FREE_BASE_WARNING)
    if _has_deuterium(mol):
        warnings.append(DEUTERIUM_WARNING)
    return warnings


def collect_input_warnings_from_smiles(smiles: str) -> list[str]:
    """Parse *smiles* and return input warnings, or [] if unparseable."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    return collect_input_warnings(mol)
