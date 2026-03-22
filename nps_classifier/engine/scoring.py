"""
engine.scoring — similarity and confidence scoring.

Computes molecular similarity scores (Tanimoto on Morgan fingerprints)
against known reference molecules for each NPS drug class, and derives
an overall confidence label that combines binary SMARTS matching with
quantitative structural similarity.
"""

from __future__ import annotations

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from engine.models import MatchResult


# ---------------------------------------------------------------------------
# Reference molecules — known examples of each controlled drug class
# ---------------------------------------------------------------------------
# These are canonical examples used to compute Tanimoto similarity.
# Adding a new class is just a new key with its representative SMILES.

REFERENCE_MOLECULES: dict[str, list[str]] = {
    "phenethylamines": [
        "CNC(C)Cc1ccc2OCOc2c1",                # MDMA
        "NC(C)Cc1ccc(F)cc1",                    # 4-fluoroamphetamine
        "NCCc1cc(Br)c(OC)cc1OC",                # 2C-B
        "COc1cc(CCN)cc(OC)c1OC",                # mescaline
        "CC(N)Cc1ccc(Br)c(OC)c1OC",             # DOB
        "CC(N)Cc1ccc(C)c(OC)c1OC",              # DOM
        "CC(N)Cc1ccc(OC)cc1",                    # PMA
        "COc1ccccc1CNCCc1cc(I)c(OC)cc1OC",      # 25I-NBOMe
        "NCCc1cc(I)c(OC)cc1OC",                 # 2C-I
    ],
}

_FP_RADIUS = 2
_FP_NBITS = 2048

_MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(
    radius=_FP_RADIUS, fpSize=_FP_NBITS,
)


# ---------------------------------------------------------------------------
# Core similarity functions
# ---------------------------------------------------------------------------

def _morgan_fp(mol: Chem.Mol) -> DataStructs.ExplicitBitVect:
    """Compute a Morgan fingerprint for *mol*."""
    return _MORGAN_GEN.GetFingerprint(mol)


def compute_tanimoto(mol: Chem.Mol, reference_smiles: str) -> float:
    """Tanimoto similarity between *mol* and a reference SMILES string.

    Uses Morgan fingerprints (radius 2, 2048 bits).
    Returns 0.0 if the reference SMILES cannot be parsed.
    """
    ref = Chem.MolFromSmiles(reference_smiles)
    if ref is None:
        return 0.0
    return DataStructs.TanimotoSimilarity(_morgan_fp(mol), _morgan_fp(ref))


def compute_class_similarity(
    mol: Chem.Mol,
    class_name: str,
) -> dict:
    """Score *mol* against every reference molecule in *class_name*.

    Returns a dict with:
        max_similarity    – highest Tanimoto score (float)
        mean_similarity   – arithmetic mean of all scores (float)
        best_match_smiles – SMILES of the closest reference (str)
        all_scores        – list of (smiles, score) tuples, descending
    """
    refs = REFERENCE_MOLECULES.get(class_name, [])

    if not refs:
        return {
            "max_similarity": 0.0,
            "mean_similarity": 0.0,
            "best_match_smiles": "",
            "all_scores": [],
        }

    scores = [(smi, compute_tanimoto(mol, smi)) for smi in refs]
    scores.sort(key=lambda t: t[1], reverse=True)

    best_smi, best_score = scores[0]
    mean_score = sum(s for _, s in scores) / len(scores)

    return {
        "max_similarity": best_score,
        "mean_similarity": mean_score,
        "best_match_smiles": best_smi,
        "all_scores": scores,
    }


# ---------------------------------------------------------------------------
# Confidence classification
# ---------------------------------------------------------------------------

def classify_confidence(
    matched: bool,
    excluded: bool,
    max_similarity: float,
) -> str:
    """Derive a human-readable confidence label.

    Combines binary SMARTS match status with quantitative Tanimoto
    similarity to produce one of five labels:

        High                – SMARTS match, not excluded, similarity >= 0.5
        Medium              – SMARTS match, not excluded, similarity < 0.5
        Excluded            – structurally matched but legally excluded
        Low — similarity only – no SMARTS match but similarity >= 0.4
        None                – no match and low similarity
    """
    if excluded:
        return "Excluded"
    if matched and max_similarity >= 0.5:
        return "High"
    if matched:
        return "Medium"
    if max_similarity >= 0.4:
        return "Low — similarity only"
    return "None"


# ---------------------------------------------------------------------------
# Result enrichment
# ---------------------------------------------------------------------------

def enrich_result(result: MatchResult, mol: Chem.Mol) -> MatchResult:
    """Populate *result.similarity_score* from fingerprint comparison.

    Mutates *result* in place and returns it for convenience.
    """
    sim = compute_class_similarity(mol, result.class_name)
    result.similarity_score = sim["max_similarity"]
    return result


def enrich_results(
    results: list[MatchResult],
    mol: Chem.Mol,
) -> list[MatchResult]:
    """Enrich every :class:`MatchResult` in *results* with similarity scores."""
    for r in results:
        enrich_result(r, mol)
    return results
