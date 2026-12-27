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
# Adding a new class is just a new key with its representative entries.
# Each entry has a display name and a SMILES string.

REFERENCE_MOLECULES: dict[str, list[dict[str, str]]] = {
    "phenethylamines": [
        {"name": "MDMA", "smiles": "CNC(C)Cc1ccc2OCOc2c1"},
        {"name": "4-fluoroamphetamine", "smiles": "NC(C)Cc1ccc(F)cc1"},
        {"name": "2C-B", "smiles": "NCCc1cc(OC)c(Br)cc1OC"},
        {"name": "mescaline", "smiles": "COc1cc(CCN)cc(OC)c1OC"},
        {"name": "DOB", "smiles": "CC(N)Cc1cc(OC)c(Br)cc1OC"},
        {"name": "DOM", "smiles": "CC(N)Cc1cc(OC)c(C)cc1OC"},
        {"name": "PMA", "smiles": "CC(N)Cc1ccc(OC)cc1"},
        {"name": "25I-NBOMe", "smiles": "COc1ccccc1CNCCc1cc(OC)c(I)cc1OC"},
        {"name": "2C-I", "smiles": "NCCc1cc(OC)c(I)cc1OC"},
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
        best_match_name   – name of the closest reference (str)
        best_match_smiles – SMILES of the closest reference (str)
        all_scores        – list of {name, smiles, score} dicts, descending
    """
    refs = REFERENCE_MOLECULES.get(class_name, [])

    if not refs:
        return {
            "max_similarity": 0.0,
            "mean_similarity": 0.0,
            "best_match_name": "",
            "best_match_smiles": "",
            "all_scores": [],
        }

    scores = [
        {
            "name": ref["name"],
            "smiles": ref["smiles"],
            "score": compute_tanimoto(mol, ref["smiles"]),
        }
        for ref in refs
    ]
    scores.sort(key=lambda item: item["score"], reverse=True)

    best = scores[0]
    mean_score = sum(item["score"] for item in scores) / len(scores)

    return {
        "max_similarity": best["score"],
        "mean_similarity": mean_score,
        "best_match_name": best["name"],
        "best_match_smiles": best["smiles"],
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
    """Populate similarity fields on *result* from fingerprint comparison.

    Mutates *result* in place and returns it for convenience.
    """
    sim = compute_class_similarity(mol, result.class_name)
    result.similarity_score = sim["max_similarity"]
    result.closest_reference = sim["best_match_name"]
    result.reference_scores = sim["all_scores"]
    return result


def enrich_results(
    results: list[MatchResult],
    mol: Chem.Mol,
) -> list[MatchResult]:
    """Enrich every :class:`MatchResult` in *results* with similarity scores."""
    for r in results:
        enrich_result(r, mol)
    return results
