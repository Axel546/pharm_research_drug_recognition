"""
engine.matching — substructure matching logic.

Implements SMARTS-based substructure searches against input molecules,
coordinating pattern lookup from the registry and returning structured
match results.
"""

from __future__ import annotations

from rdkit import Chem

from engine.models import MatchResult
from engine.scoring import enrich_results
from engine.smarts import registry
from engine.substituents import analyze_ring_substituents
from engine.validation import (
    validate_no_fused_rings,
    validate_qualifying_substituents,
    validate_alpha_carbon,
    validate_nitrogen,
)


# ---------------------------------------------------------------------------
# Exclusion checking
# ---------------------------------------------------------------------------

def check_exclusions(
    mol: Chem.Mol,
    exclusions: list[dict],
) -> tuple[bool, str]:
    """Check whether *mol* exactly matches any exclusion entry.

    Comparison uses non-isomeric canonical SMILES so that different input
    representations of the same molecule are correctly identified
    (e.g. different atom orderings, stereochemistry, or isotope labels).
    This is an *exact identity* check — not a substructure search.

    Returns
    -------
    (True, reason)  if the molecule matches an exclusion.
    (False, "")     otherwise.
    """
    mol_canonical = Chem.MolToSmiles(mol, isomericSmiles=False)

    for exc in exclusions:
        exc_mol = Chem.MolFromSmiles(exc["smiles"])
        if exc_mol is None:
            continue
        if Chem.MolToSmiles(exc_mol, isomericSmiles=False) == mol_canonical:
            return True, exc.get("reason", "")

    return False, ""


# ---------------------------------------------------------------------------
# Pattern matching
# ---------------------------------------------------------------------------

def match_patterns(
    mol: Chem.Mol,
    patterns: list[dict],
) -> list[dict]:
    """Run every SMARTS *pattern* against *mol*.

    Returns a list of dicts — one for each pattern that matched — each
    augmented with a ``"matched_atoms"`` key holding the tuple of atom
    indices returned by ``mol.GetSubstructMatch()``.
    """
    hits: list[dict] = []

    for pat in patterns:
        query = Chem.MolFromSmarts(pat["smarts"])
        if query is None:
            continue
        if mol.HasSubstructMatch(query):
            matched_atoms = mol.GetSubstructMatch(query)
            hit = dict(pat)
            hit["matched_atoms"] = matched_atoms
            hits.append(hit)

    return hits


# ---------------------------------------------------------------------------
# Main entry points
# ---------------------------------------------------------------------------

def check_molecule(mol: Chem.Mol) -> list[MatchResult]:
    """Classify *mol* against every registered NPS drug class.

    For each class in the registry the function:

    1. Checks exclusions first (exact molecular identity).
    2. Runs SMARTS pattern matching.
    3. Builds a :class:`MatchResult` recording the outcome.

    If the molecule is excluded, the result still records
    ``matched=True`` (the structure *does* match the scaffold) with
    ``excluded=True`` and the statutory reason — this distinction
    matters for legal/forensic reporting.

    After building the results, similarity scores are computed via
    :func:`engine.scoring.enrich_results` using Morgan-fingerprint
    Tanimoto similarity against known reference molecules.
    """
    results: list[MatchResult] = []

    for class_name in registry.get_all_classes():
        exclusions = registry.get_exclusions(class_name)
        patterns = registry.get_patterns(class_name)

        excluded, reason = check_exclusions(mol, exclusions)
        hits = match_patterns(mol, patterns)

        if excluded and hits:
            all_atoms = {a for h in hits for a in h["matched_atoms"]}
            results.append(MatchResult(
                class_name=class_name,
                matched=True,
                matched_patterns=[h["name"] for h in hits],
                excluded=True,
                exclusion_reason=reason,
                highlighted_atoms=sorted(all_atoms),
            ))
        elif hits:
            all_atoms = {a for h in hits for a in h["matched_atoms"]}
            results.append(MatchResult(
                class_name=class_name,
                matched=True,
                matched_patterns=[h["name"] for h in hits],
                highlighted_atoms=sorted(all_atoms),
            ))
        else:
            results.append(MatchResult(
                class_name=class_name,
                matched=False,
                matched_patterns=[],
            ))

    results = enrich_results(results, mol)

    subs = analyze_ring_substituents(mol)
    for r in results:
        if r.matched and not r.excluded:
            r.ring_substituents = subs

    for r in results:
        if r.matched and not r.excluded:
            validate_no_fused_rings(mol, r)
            validate_qualifying_substituents(mol, r)
            validate_alpha_carbon(mol, r)
            validate_nitrogen(mol, r)

    return results


def check_smiles(smiles: str) -> list[MatchResult]:
    """Parse a SMILES string and classify it against all registered classes.

    Convenience wrapper around :func:`check_molecule`.  Returns an empty
    list if the SMILES cannot be parsed by RDKit.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    return check_molecule(mol)
