"""
tests.test_matching — integration tests for the full matching pipeline.

Exercises the end-to-end flow: SMILES input → RDKit parsing → registry
lookup → exclusion check → SMARTS matching → MatchResult output.

These complement the unit-level SMARTS tests in test_phenethylamines.py
by validating that check_smiles / check_molecule correctly wire together
the registry, exclusion logic, pattern matching, and dataclass output.
"""

import pytest
from rdkit import Chem

from engine.matching import check_smiles, check_molecule
from engine.models import MatchResult
from engine.smarts import registry


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _phen_result(results: list[MatchResult]) -> MatchResult:
    """Extract the phenethylamines result from a results list."""
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


# ---------------------------------------------------------------------------
# Group 1 — check_smiles basic behaviour
# ---------------------------------------------------------------------------

class TestCheckSmilesBasic:

    def test_valid_smiles_match(self):
        """MDMA is a ring-substituted phenethylamine → non-empty list,
        matched=True, excluded=False, matched_patterns populated."""
        results = check_smiles("CNC(C)Cc1ccc2OCOc2c1")

        assert results, "check_smiles should return a non-empty list"
        r = _phen_result(results)
        assert r.matched is True
        assert r.excluded is False
        assert len(r.matched_patterns) > 0

    def test_valid_smiles_no_match(self):
        """Caffeine has no phenethylamine backbone → matched=False."""
        results = check_smiles("Cn1c(=O)c2c(ncn2C)n(C)c1=O")

        assert results, "valid SMILES should still produce results"
        r = _phen_result(results)
        assert r.matched is False

    def test_invalid_smiles(self):
        """Unparseable SMILES → empty list (no results at all)."""
        results = check_smiles("not_a_molecule")
        assert results == []

    def test_empty_string(self):
        """Empty string is unparseable → empty list."""
        results = check_smiles("")
        assert results == []


# ---------------------------------------------------------------------------
# Group 2 — Exclusion pipeline
# ---------------------------------------------------------------------------

class TestExclusionPipeline:

    def test_methoxyphenamine_excluded(self):
        """Methoxyphenamine is structurally a ring-substituted
        phenethylamine but is carved out by name in the Act.  The
        pipeline should report matched=True, excluded=True, and provide
        a non-empty exclusion_reason."""
        results = check_smiles("CNC(C)Cc1ccccc1OC")
        r = _phen_result(results)

        assert r.matched is True
        assert r.excluded is True
        assert isinstance(r.exclusion_reason, str)
        assert len(r.exclusion_reason) > 0

    def test_mdma_not_excluded(self):
        """MDMA is not in the exclusions list → excluded=False and
        exclusion_reason is empty."""
        results = check_smiles("CNC(C)Cc1ccc2OCOc2c1")
        r = _phen_result(results)

        assert r.excluded is False
        assert r.exclusion_reason == ""


# ---------------------------------------------------------------------------
# Group 3 — MatchResult structure validation
# ---------------------------------------------------------------------------

class TestMatchResultStructure:

    def test_matched_result_fields(self):
        """For a matched molecule, verify all MatchResult field types."""
        results = check_smiles("CNC(C)Cc1ccc2OCOc2c1")  # MDMA
        r = _phen_result(results)

        assert r.class_name == "phenethylamines"
        assert isinstance(r.matched_patterns, list)
        assert all(isinstance(p, str) for p in r.matched_patterns)
        assert isinstance(r.highlighted_atoms, list)
        assert all(isinstance(a, int) for a in r.highlighted_atoms)
        assert isinstance(r.similarity_score, float)
        assert r.similarity_score > 0.0

    def test_unmatched_result_fields(self):
        """For an unmatched molecule, matched_patterns and
        highlighted_atoms should be empty lists."""
        results = check_smiles("Cn1c(=O)c2c(ncn2C)n(C)c1=O")  # caffeine
        r = _phen_result(results)

        assert r.matched is False
        assert r.matched_patterns == []
        assert r.highlighted_atoms == []

    def test_result_is_matchresult_instance(self):
        """Every entry returned by check_smiles should be a MatchResult."""
        results = check_smiles("CNC(C)Cc1ccc2OCOc2c1")
        for r in results:
            assert isinstance(r, MatchResult)


# ---------------------------------------------------------------------------
# Group 4 — Registry integration
# ---------------------------------------------------------------------------

class TestRegistryIntegration:

    def test_one_result_per_registered_class(self):
        """check_molecule should return exactly one MatchResult per
        registered drug class.  Written against the registry so the
        assertion stays correct when cathinones/tryptamines are added."""
        mol = Chem.MolFromSmiles("CNC(C)Cc1ccc2OCOc2c1")
        results = check_molecule(mol)

        registered = registry.get_all_classes()
        assert len(results) == len(registered)

    def test_class_names_match_registry(self):
        """The class_name in each MatchResult should correspond to a
        registered class."""
        mol = Chem.MolFromSmiles("NCCc1cc(Br)c(OC)cc1OC")  # 2C-B
        results = check_molecule(mol)

        registered = set(registry.get_all_classes())
        result_classes = {r.class_name for r in results}
        assert result_classes == registered


# ---------------------------------------------------------------------------
# Group 5 — Edge cases through the full pipeline
# ---------------------------------------------------------------------------

class TestEdgeCasesPipeline:

    def test_amphetamine_not_matched(self):
        """Amphetamine has no ring substitution → matched=False through
        the full pipeline.  It is controlled as a named substance, not
        under the generic phenethylamine clause."""
        results = check_smiles("NC(C)Cc1ccccc1")
        r = _phen_result(results)
        assert r.matched is False

    def test_tyramine_rejected_by_validation(self):
        """Tyramine (4-hydroxyphenethylamine) matches the SMARTS patterns
        (para-OH makes the ring carbon [cH0]), but the post-match
        validation layer now correctly rejects it: hydroxyl is not a
        qualifying substituent type under the Act (must be alkyl, alkoxy,
        alkylenedioxy, or halide).

        Previously this was a known over-inclusion; the validation layer
        in engine.validation now enforces the substituent-type requirement."""
        results = check_smiles("NCCc1ccc(O)cc1")
        r = _phen_result(results)
        assert r.matched is False
        assert r.excluded is False
        assert len(r.rejection_reasons) > 0

    def test_long_chain_still_matches(self):
        """A molecule with a long alkyl tail appended to the ring should
        still parse and match correctly — the phenethylamine core with
        a fluorine ring substitution is intact.

        SMILES: NCCc1ccc(F)cc1CCCCCCCCCC  (4-fluoro-2-decylphenethylamine)

        This verifies the pipeline does not break on unusual/large
        molecules."""
        smiles = "NCCc1ccc(F)cc1CCCCCCCCCC"
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None, "RDKit should parse this SMILES"

        results = check_smiles(smiles)
        r = _phen_result(results)
        assert r.matched is True
        assert len(r.highlighted_atoms) > 0

    def test_check_molecule_with_mol_object(self):
        """check_molecule should accept a pre-parsed Mol object and
        produce the same classification as check_smiles."""
        smiles = "NCCc1cc(Br)c(OC)cc1OC"  # 2C-B
        mol = Chem.MolFromSmiles(smiles)

        results_mol = check_molecule(mol)
        results_smi = check_smiles(smiles)

        assert len(results_mol) == len(results_smi)
        for rm, rs in zip(results_mol, results_smi):
            assert rm.class_name == rs.class_name
            assert rm.matched == rs.matched
            assert rm.excluded == rs.excluded
            assert rm.matched_patterns == rs.matched_patterns
