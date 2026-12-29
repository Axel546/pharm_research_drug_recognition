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


def mol_for_classification(mol: Chem.Mol) -> Chem.Mol:
    """Return a copy in which every hydrogen isotope is an implicit H.

    RDKit keeps [2H] and other hydrogen isotopes as explicit atoms.  Those
    atoms would otherwise be treated as substituents, change ring-hydrogen
    counts, alter exclusion SMILES, and add fingerprint bits.  Classification
    therefore runs on this working copy.  Stereochemistry is preserved.
    The original molecule is left unchanged for the deuterium advisory and
    for drawing.
    """
    params = Chem.RemoveHsParameters()
    params.removeIsotopes = True
    return Chem.RemoveHs(Chem.Mol(mol), params)


def _original_atom_indices(original: Chem.Mol, work: Chem.Mol) -> list[int]:
    """Map working-copy atom indices back to *original* atom indices."""
    if original.GetNumAtoms() == work.GetNumAtoms():
        return list(range(original.GetNumAtoms()))

    kept = [
        atom.GetIdx()
        for atom in original.GetAtoms()
        if not (atom.GetAtomicNum() == 1 and atom.GetIsotope() != 0)
    ]
    if len(kept) != work.GetNumAtoms():
        kept = [
            atom.GetIdx()
            for atom in original.GetAtoms()
            if atom.GetAtomicNum() != 1
        ]
    return kept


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
# Reasons when no backbone SMARTS matches
# ---------------------------------------------------------------------------

_REASON_NO_BENZENE = (
    "No benzene ring was found, so the phenethylamine generic definition "
    "does not apply."
)
_REASON_NO_BACKBONE = (
    "No phenethylamine backbone (benzene ring–C–C–N) was found, so the "
    "generic definition does not apply."
)
_REASON_PROTONATED = (
    "The amine nitrogen is charged or protonated. The app is designed for "
    "the neutral free base; please re-enter the structure without charges "
    "or counter-ions."
)
_REASON_BETA = (
    "The carbon next to the ring (the β-position) is substituted; the "
    "statutory backbones have an unsubstituted CH2 at this position."
)
_REASON_ALPHA_TWO = (
    "The α-carbon has two substituents; the backbones allow at most one "
    "α-substituent (methyl or ethyl)."
)
_REASON_N_TWO = (
    "The nitrogen has two substituents; the definition covers N-alkyl "
    "(one alkyl group) only."
)
_REASON_CHAIN_RING = (
    "The side chain is part of a ring, so the structure is not one of the "
    "six statutory phenethylamine backbones."
)
_REASON_NO_RING_SUB = (
    "No ring substituent: the generic definition requires substitution in "
    "the ring. Unsubstituted backbones fall outside this definition; some "
    "(e.g. amphetamine, methamphetamine) are controlled as individually "
    "listed substances, which this tool does not check."
)
_REASON_FALLBACK = (
    "The structure does not match the phenethylamine generic definition."
)


def _benzene_rings(mol: Chem.Mol) -> list[tuple[int, ...]]:
    rings: list[tuple[int, ...]] = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6:
            continue
        if all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6
            and mol.GetAtomWithIdx(i).GetIsAromatic()
            for i in ring
        ):
            rings.append(ring)
    return rings


def _candidate_chains(mol: Chem.Mol, benzene_atoms: set[int]) -> list[tuple[int, int, int, int]]:
    """Return (ring_c, beta_c, alpha_c, nitrogen) chains from a benzene ring."""
    chains: list[tuple[int, int, int, int]] = []
    for ring_idx in benzene_atoms:
        ring_atom = mol.GetAtomWithIdx(ring_idx)
        for beta in ring_atom.GetNeighbors():
            if beta.GetAtomicNum() != 6 or beta.GetIdx() in benzene_atoms:
                continue
            for alpha in beta.GetNeighbors():
                if alpha.GetIdx() == ring_idx or alpha.GetAtomicNum() != 6:
                    continue
                for nitrogen in alpha.GetNeighbors():
                    if nitrogen.GetIdx() == beta.GetIdx():
                        continue
                    if nitrogen.GetAtomicNum() != 7:
                        continue
                    chains.append((ring_idx, beta.GetIdx(), alpha.GetIdx(), nitrogen.GetIdx()))
    return chains


def _nitrogen_is_charged(mol: Chem.Mol, n_idx: int) -> bool:
    atom = mol.GetAtomWithIdx(n_idx)
    return atom.GetFormalCharge() != 0 or atom.GetTotalDegree() > 3


def explain_unmatched(mol: Chem.Mol) -> list[str]:
    """Return at least one plain-language reason why no backbone matched."""
    rings = _benzene_rings(mol)
    if not rings:
        return [_REASON_NO_BENZENE]

    benzene_atoms = {idx for ring in rings for idx in ring}
    chains = _candidate_chains(mol, benzene_atoms)
    if not chains:
        return [_REASON_NO_BACKBONE]

    neutral_chains = [
        chain for chain in chains if not _nitrogen_is_charged(mol, chain[3])
    ]
    if not neutral_chains:
        return [_REASON_PROTONATED]

    # Prefer the most specific structural problem among neutral chains.
    saw_ring = False
    saw_beta = False
    saw_alpha = False
    saw_n_two = False
    saw_unsubstituted = False

    for ring_idx, beta_idx, alpha_idx, n_idx in neutral_chains:
        beta = mol.GetAtomWithIdx(beta_idx)
        alpha = mol.GetAtomWithIdx(alpha_idx)
        nitrogen = mol.GetAtomWithIdx(n_idx)

        chain_in_ring = beta.IsInRing() or alpha.IsInRing() or nitrogen.IsInRing()
        if chain_in_ring:
            saw_ring = True
            continue

        if beta.GetTotalNumHs() != 2 or beta.GetDegree() != 2:
            saw_beta = True
            continue

        alpha_substituents = [
            nbr for nbr in alpha.GetNeighbors()
            if nbr.GetIdx() not in (beta_idx, n_idx) and nbr.GetAtomicNum() != 1
        ]
        if len(alpha_substituents) > 1 or alpha.GetTotalNumHs() == 0:
            saw_alpha = True
            continue

        n_substituents = [
            nbr for nbr in nitrogen.GetNeighbors()
            if nbr.GetIdx() != alpha_idx and nbr.GetAtomicNum() != 1
        ]
        if len(n_substituents) > 1 or nitrogen.GetTotalNumHs() == 0:
            saw_n_two = True
            continue

        ring_atom = mol.GetAtomWithIdx(ring_idx)
        extra_substituted = False
        target_ring = None
        for ring in rings:
            if ring_idx in ring:
                target_ring = ring
                break
        if target_ring is not None:
            for idx in target_ring:
                if idx == ring_idx:
                    continue
                if mol.GetAtomWithIdx(idx).GetTotalNumHs() == 0:
                    extra_substituted = True
                    break
        if not extra_substituted:
            saw_unsubstituted = True
            continue

        # Backbone looks fine but the SMARTS still failed.
        return [_REASON_FALLBACK]

    if saw_ring:
        return [_REASON_CHAIN_RING]
    if saw_beta:
        return [_REASON_BETA]
    if saw_alpha:
        return [_REASON_ALPHA_TWO]
    if saw_n_two:
        return [_REASON_N_TWO]
    if saw_unsubstituted:
        return [_REASON_NO_RING_SUB]
    return [_REASON_FALLBACK]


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

    Hydrogen isotopes are converted to ordinary implicit hydrogens once,
    before any classification step.  Highlighted atom indices are mapped
    back to the original molecule so the drawn structure stays aligned.
    """
    original = mol
    mol = mol_for_classification(original)
    index_map = _original_atom_indices(original, mol)

    def _map_atoms(indices) -> list[int]:
        mapped = []
        for idx in indices:
            if 0 <= idx < len(index_map):
                mapped.append(index_map[idx])
            else:
                mapped.append(idx)
        return sorted(set(mapped))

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
                highlighted_atoms=_map_atoms(all_atoms),
            ))
        elif hits:
            all_atoms = {a for h in hits for a in h["matched_atoms"]}
            results.append(MatchResult(
                class_name=class_name,
                matched=True,
                matched_patterns=[h["name"] for h in hits],
                highlighted_atoms=_map_atoms(all_atoms),
            ))
        else:
            results.append(MatchResult(
                class_name=class_name,
                matched=False,
                matched_patterns=[],
                rejection_reasons=explain_unmatched(mol),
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
