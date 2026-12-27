"""
tests.test_phenethylamines — tests for phenethylamine classification.

Validates that the SMARTS patterns in engine.smarts.phenethylamines correctly
identify ring-substituted phenethylamines controlled under Ireland's Misuse
of Drugs Act 1977 generic clause, while rejecting unsubstituted backbones,
unrelated scaffolds, and the explicitly excluded methoxyphenamine.
"""

import pytest
from rdkit import Chem

from engine.smarts.phenethylamines import get_patterns, get_exclusions


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def matches_any_pattern(smiles: str) -> bool:
    """Return True if *smiles* matches at least one phenethylamine SMARTS.

    Parses each SMARTS from the PATTERNS list and runs an RDKit substructure
    match.  Returns False if the SMILES cannot be parsed.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    for pattern in get_patterns():
        query = Chem.MolFromSmarts(pattern["smarts"])
        if query is not None and mol.HasSubstructMatch(query):
            return True
    return False


def is_excluded(smiles: str) -> bool:
    """Return True if *smiles* matches any entry in the EXCLUSIONS list.

    Uses bidirectional substructure matching (mol contains exclusion AND
    exclusion contains mol) to confirm structural identity rather than
    mere substructure containment.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    for exc in get_exclusions():
        exc_mol = Chem.MolFromSmiles(exc["smiles"])
        if exc_mol is None:
            continue
        if mol.HasSubstructMatch(exc_mol) and exc_mol.HasSubstructMatch(mol):
            return True
    return False


# ---------------------------------------------------------------------------
# SMARTS / SMILES validity — all pattern strings must parse in RDKit
# ---------------------------------------------------------------------------

def test_all_smarts_parse():
    """Every SMARTS string in PATTERNS must be parseable by RDKit."""
    for p in get_patterns():
        query = Chem.MolFromSmarts(p["smarts"])
        assert query is not None, f"SMARTS failed to parse: {p['name']}"


def test_all_exclusion_smiles_parse():
    """Every SMILES string in EXCLUSIONS must be parseable by RDKit."""
    for e in get_exclusions():
        mol = Chem.MolFromSmiles(e["smiles"])
        assert mol is not None, f"SMILES failed to parse: {e['name']}"


# ---------------------------------------------------------------------------
# Known positives — ring-substituted phenethylamines that MUST match
# ---------------------------------------------------------------------------
# These compounds are structurally derived from one of the six statutory
# phenethylamine backbones with at least one aromatic ring substitution
# (alkyl, alkoxy, alkylenedioxy, or halide).  Every one should trigger
# at least one of the three positional SMARTS patterns.

KNOWN_POSITIVES = [
    pytest.param(
        "CNC(C)Cc1ccc2OCOc2c1",
        id="MDMA — alkylenedioxy + alpha-methyl + N-methyl",
    ),
    pytest.param(
        "NC(C)Cc1ccc(F)cc1",
        id="4-fluoroamphetamine — halide (F) ring sub, alpha-methyl",
    ),
    pytest.param(
        "COc1cc(CCN)cc(OC)c1OC",
        id="mescaline — triple alkoxy (3,4,5-trimethoxy)",
    ),
    pytest.param(
        "NCCc1cc(OC)c(Br)cc1OC",
        id="2C-B — halide (Br) + alkoxy (2,5-diOMe)",
    ),
    pytest.param(
        "CC(N)Cc1cc(OC)c(Br)cc1OC",
        id="DOB — halide (Br) + alkoxy + alpha-methyl",
    ),
    pytest.param(
        "NCCc1cc(OC)c(I)cc1OC",
        id="2C-I — halide (I) + alkoxy (2,5-diOMe)",
    ),
    # 25I-NBOMe: N-(2-methoxybenzyl)-2,5-dimethoxy-4-iodophenethylamine.
    # The N-benzyl makes the amine secondary (NX3;H1), which is fine.
    # Note: the incorrect SMILES COc1ccc(CNNCCc2...)cc1 has an N-N
    # hydrazine bond — the correct SMILES places C between the two N.
    pytest.param(
        "COc1ccccc1CNCCc1cc(OC)c(I)cc1OC",
        id="25I-NBOMe — complex N-sub + I + diOMe ring subs",
    ),
    pytest.param(
        "CC(N)Cc1cc(OC)c(C)cc1OC",
        id="DOM — alkyl (4-Me) + alkoxy (2,5-diOMe) + alpha-methyl",
    ),
    pytest.param(
        "CC(N)Cc1ccc(OC)cc1",
        id="PMA — single alkoxy (4-OMe) + alpha-methyl",
    ),
]


@pytest.mark.parametrize("smiles", KNOWN_POSITIVES)
def test_known_positives(smiles):
    assert matches_any_pattern(smiles), (
        f"{smiles} should match at least one phenethylamine pattern"
    )


# ---------------------------------------------------------------------------
# Known negatives — compounds that must NOT match
# ---------------------------------------------------------------------------

KNOWN_NEGATIVES = [
    # Unsubstituted backbones — controlled individually as named substances,
    # NOT under the generic clause (no ring substitution).
    pytest.param(
        "NC(C)Cc1ccccc1",
        id="amphetamine — no ring sub (controlled as named substance)",
    ),
    pytest.param(
        "CNC(C)Cc1ccccc1",
        id="methamphetamine — no ring sub (controlled as named substance)",
    ),

    # Completely unrelated scaffolds
    pytest.param(
        "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        id="caffeine — purine, no phenethylamine backbone",
    ),
    pytest.param(
        "CC(=O)Nc1ccc(O)cc1",
        id="paracetamol — amide linkage, no CH2-C-N chain",
    ),

    # Indole scaffold — ethylamine is on the 5-membered pyrrole ring,
    # not on a 6-membered phenyl ring, so the 6-atom ring SMARTS won't match.
    pytest.param(
        "NCCc1c[nH]c2ccccc12",
        id="tryptamine — indole scaffold, chain on 5-membered ring",
    ),

    # Cathinone — beta-keto (C=O at benzylic position) replaces the CH2
    # required by the backbone SMARTS.  The carbonyl carbon is sp2 / CX3,
    # not CH2, so the pattern correctly rejects it.
    pytest.param(
        "NC(C)C(=O)c1ccccc1",
        id="cathinone — beta-keto replaces benzylic CH2",
    ),
]


@pytest.mark.parametrize("smiles", KNOWN_NEGATIVES)
def test_known_negatives(smiles):
    assert not matches_any_pattern(smiles), (
        f"{smiles} should NOT match any phenethylamine pattern"
    )


# ---------------------------------------------------------------------------
# Exclusion test — methoxyphenamine
# ---------------------------------------------------------------------------
# Methoxyphenamine (2-methoxyphenyl-1-methylaminopropane, PubChem CID 4117)
# is structurally a ring-substituted phenethylamine (2-methoxy, alpha-methyl, N-methyl) and
# therefore WILL match the SMARTS patterns.  The Act explicitly carves it
# out: "any substance (not being methoxyphenamine) structurally derived
# from…".  So the patterns match it, but the EXCLUSIONS list must catch it
# so the classification pipeline can remove it.

METHOXYPHENAMINE = "CNC(C)Cc1ccccc1OC"


class TestExclusions:
    def test_methoxyphenamine_matches_smarts(self):
        """Methoxyphenamine should structurally match the SMARTS (it IS the
        scaffold — 2-methoxy, alpha-methyl, N-methyl phenethylamine)."""
        assert matches_any_pattern(METHOXYPHENAMINE)

    def test_methoxyphenamine_is_excluded(self):
        """Methoxyphenamine must appear in the exclusion list."""
        assert is_excluded(METHOXYPHENAMINE)

    def test_exclusion_entry_has_reason(self):
        """The exclusion entry should carry a human-readable reason."""
        exclusions = get_exclusions()
        names = [e["name"] for e in exclusions]
        assert "methoxyphenamine" in names
        entry = next(e for e in exclusions if e["name"] == "methoxyphenamine")
        assert entry["reason"], "exclusion reason must not be empty"


# ---------------------------------------------------------------------------
# Edge cases — document match/no-match behaviour and explain why
# ---------------------------------------------------------------------------

class TestEdgeCases:

    def test_plain_phenethylamine_no_match(self):
        """Phenethylamine itself (NCCc1ccccc1) has NO ring substitution and
        no alpha-substituent.  It must NOT match — the generic clause
        requires at least one ring substitution from the qualifying types.
        All ring carbons except the chain carbon are [cH1], so no pattern
        finds an additional [cH0]."""
        assert not matches_any_pattern("NCCc1ccccc1")

    def test_tyramine_matches_known_over_inclusion(self):
        """Tyramine (4-hydroxyphenethylamine, NCCc1ccc(O)cc1) has a para-OH
        on the ring, making that carbon [cH0].  The para pattern matches.

        KNOWN LIMITATION: Hydroxyl is NOT one of the qualifying ring
        substituent types listed in the Act (alkyl, alkoxy, alkylenedioxy,
        halide).  The Act says "whether or not further substituted by one
        or more other univalent substituents" — meaning -OH may appear
        alongside a qualifying substituent, but -OH ALONE does not trigger
        the clause.  Our [cH0] approach cannot distinguish substituent
        types, so tyramine is a false positive.

        This is acceptable for a prototype; a production classifier should
        add type-aware ring-substituent filtering downstream."""
        assert matches_any_pattern("NCCc1ccc(O)cc1")

    def test_dopamine_matches_structural(self):
        """Dopamine (3,4-dihydroxyphenethylamine, NCCc1ccc(O)c(O)c1) has
        two hydroxyl groups on the ring → two additional [cH0] atoms.  The
        meta and ortho patterns match.

        Dopamine IS structurally a ring-substituted phenethylamine, so the
        match is structurally correct.  It is a natural neurotransmitter,
        not a controlled substance under the generic clause.  Like tyramine,
        hydroxyl-only substitution is a known over-inclusion of the [cH0]
        approach (see tyramine note above).  Downstream scoring or manual
        review would filter this out."""
        assert matches_any_pattern("NCCc1ccc(O)c(O)c1")

    def test_nn_diethyl_does_not_match(self):
        """N,N-Diethyl-4-methoxyphenethylamine (CCN(CC)CCc1ccc(OC)cc1) has
        a TERTIARY amine: N is bonded to two ethyl groups plus the alpha
        carbon → NX3 with H0 (no hydrogen on N).

        Our SMARTS require [NX3;H1,H2] (primary or secondary only), so
        this compound correctly does NOT match.  The six statutory backbones
        specify "N-alkyl" (one alkyl → secondary), not "N,N-dialkyl".

        If future legal interpretation extends the generic clause to cover
        tertiary amines, the H constraint should be relaxed to [NX3] or
        [NX3;H0,H1,H2]."""
        assert not matches_any_pattern("CCN(CC)CCc1ccc(OC)cc1")
