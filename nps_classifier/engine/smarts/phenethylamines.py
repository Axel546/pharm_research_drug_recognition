"""
engine.smarts.phenethylamines — SMARTS patterns for the phenethylamine class.

Implements inclusion and exclusion patterns for identifying phenethylamine-
type NPS as generically defined under Ireland's Misuse of Drugs Act 1977
(as amended).  The Act's generic clause controls substances structurally
derived from six phenethylamine parent scaffolds by substitution in the
aromatic ring with alkyl, alkoxy, alkylenedioxy, or halide groups.

Legal source
    Phenethylamine generic clause: Misuse of Drugs Act 1977, Schedule,
    paragraph 1A(l) (inserted by the Misuse of Drugs (Amendment) Act 2015);
    Misuse of Drugs Regulations 2017 (S.I. No. 173 of 2017), Schedule 1,
    paragraph 1(l).
"""

from engine.legal import LEGAL_CITATION

# ---------------------------------------------------------------------------
# LEGAL CONTEXT
# ---------------------------------------------------------------------------
# The generic phenethylamine clause controls any substance (NOT being
# methoxyphenamine) structurally derived from one of six parent backbones:
#
#   1. Phenethylamine                        C6H5-CH2-CH2-NH2
#   2. N-alkylphenethylamine                 C6H5-CH2-CH2-NHR
#   3. α-Methylphenethylamine (amphetamine)  C6H5-CH2-CH(CH3)-NH2
#   4. N-alkyl-α-methylphenethylamine        C6H5-CH2-CH(CH3)-NHR
#   5. α-Ethylphenethylamine                 C6H5-CH2-CH(CH2CH3)-NH2
#   6. N-alkyl-α-ethylphenethylamine         C6H5-CH2-CH(CH2CH3)-NHR
#
# ...by substitution in the aromatic ring TO ANY EXTENT with alkyl, alkoxy,
# alkylenedioxy, or halide substituents — whether or not further substituted
# in the ring by one or more other univalent substituents.
#
# CRITICAL: The generic clause REQUIRES at least one qualifying ring
# substitution.  Unsubstituted backbones (e.g. plain amphetamine or plain
# methamphetamine) are NOT captured by the generic clause — they are
# controlled as individually named substances elsewhere in the Act's
# schedules.  Our SMARTS patterns enforce this by requiring at least one
# additional [cH0] ring atom beyond the chain attachment point.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SMARTS DESIGN
# ---------------------------------------------------------------------------
#
# Backbone fragment:  -[CH2]-[CX4;H1,H2]-[NX3;H1,H2]
#
#   [CH2]           Benzylic methylene — always CH2 in the six statutory
#                   phenethylamine backbones (connects the aromatic ring to
#                   the α-carbon).
#
#   [CX4;H1,H2]    α-Carbon (sp3, aliphatic).
#                     H2 → no α-substituent          (backbones 1 & 2)
#                     H1 → one α-substituent, i.e.
#                           methyl (backbones 3 & 4)
#                           or ethyl (backbones 5 & 6)
#                   H0 (α,α-disubstituted) is excluded because it does not
#                   appear among the six statutory backbones.
#
#   [NX3;H1,H2]    Amine nitrogen.
#                     H2 → primary amine   (NH2)
#                     H1 → secondary amine (NHR, i.e. N-alkyl)
#                   Tertiary amines (H0) are excluded — the Act specifies
#                   "N-alkyl" (one alkyl), not "N,N-dialkyl".
#
# Ring-substitution test — the [cH0] trick:
#
#   In an unsubstituted benzene ring every aromatic carbon carries one
#   implicit hydrogen, giving [cH1].  The single ring carbon bonded to
#   the ethylamine chain loses its hydrogen and becomes [cH0].  Therefore,
#   any ADDITIONAL [cH0] in the same ring proves the presence of a genuine
#   substituent (F, Cl, Br, I, -O-alkyl, -CH2-, fused ring junction, etc.).
#
#   SMARTS cannot express "some OTHER ring atom is [cH0]" in a position-
#   independent way, so we use three patterns that fix the ring distance
#   between the substituent ([cH0]) and the chain carbon:
#
#     • 1 bond apart  → ortho   (covers both ortho positions)
#     • 2 bonds apart → meta    (covers both meta positions)
#     • 3 bonds apart → para    (covers the single para position)
#
#   RDKit's substructure matcher tries all valid atom mappings in both
#   ring-traversal directions, so each pattern covers both symmetric
#   positions.  Together the three patterns exhaustively cover all five
#   non-chain ring positions.
#
# Note on fused-ring systems:
#   In fused aromatics (e.g. naphthalene), ring-junction carbons are also
#   [cH0], so the backbone SMARTS can still match.  The post-match
#   fused-ring check in engine.validation then rejects any fusion other
#   than an alkylenedioxy bridge, because a fused ring is bivalent.
# ---------------------------------------------------------------------------

_LEGAL_REF = LEGAL_CITATION

# Shared backbone fragment (chain from ring carbon to nitrogen).
# Expressed as a branch off the ring atom that bears the ethylamine chain.
_BACKBONE = "-[CH2]-[CX4;H1,H2]-[NX3;H1,H2]"


PATTERNS: list[dict] = [
    # ------------------------------------------------------------------
    # Ortho:  [cH0] is 1 ring bond from the chain-bearing carbon.
    #
    #   Ring layout matched (sub = substituent, chain = ethylamine):
    #
    #       sub ── chain
    #        \      /
    #     c ── c ── c
    #         |
    #         c
    #
    #   Covers 2-substituted and 6-substituted phenethylamines.
    #   Methoxyphenamine (2-methoxy, PubChem CID 4117) is caught here
    #   but removed by the exclusion list.
    # ------------------------------------------------------------------
    {
        "name": "ring_sub_phenethylamine_ortho",
        "smarts": f"[cH0]1[c]({_BACKBONE})[c][c][c][c]1",
        "description": (
            "Ring-substituted phenethylamine with a substituent ortho "
            "(1 ring bond) to the ethylamine chain.  Covers all six "
            "statutory backbones (optional alpha-methyl/ethyl, optional "
            "N-alkyl).  Examples: 2C-B (2-bromo position), DOB (2-methoxy "
            "position).  Also matches methoxyphenamine (2-methoxy), which "
            "is removed by the exclusion list."
        ),
        "legal_reference": _LEGAL_REF,
    },
    # ------------------------------------------------------------------
    # Meta:  [cH0] is 2 ring bonds from the chain-bearing carbon.
    #
    #       sub        chain
    #        \          /
    #     c ── c ── c ── c
    #
    #   Covers 3-substituted and 5-substituted phenethylamines.
    #   Matches mescaline (3,4,5-trimethoxy meta positions) and MDMA
    #   (3,4-methylenedioxy — the O-bearing carbon meta to the chain).
    # ------------------------------------------------------------------
    {
        "name": "ring_sub_phenethylamine_meta",
        "smarts": f"[cH0]1[c][c]({_BACKBONE})[c][c][c]1",
        "description": (
            "Ring-substituted phenethylamine with a substituent meta "
            "(2 ring bonds) to the ethylamine chain.  Examples: mescaline "
            "(3,5-dimethoxy positions), MDMA (3,4-methylenedioxy — the "
            "oxygen-bearing carbon meta to the chain)."
        ),
        "legal_reference": _LEGAL_REF,
    },
    # ------------------------------------------------------------------
    # Para:  [cH0] is 3 ring bonds from the chain-bearing carbon.
    #
    #     chain ── c ── c ── sub
    #        \              /
    #     c ── c ── c ── c
    #
    #   Covers 4-substituted phenethylamines.
    #   Matches 4-fluoroamphetamine, 4-methylthioamphetamine, the
    #   4-bromo in DOB / 2C-B, the 4-methoxy in DOM / TMA, etc.
    # ------------------------------------------------------------------
    {
        "name": "ring_sub_phenethylamine_para",
        "smarts": f"[cH0]1[c][c][c]({_BACKBONE})[c][c]1",
        "description": (
            "Ring-substituted phenethylamine with a substituent para "
            "(3 ring bonds) to the ethylamine chain.  Examples: "
            "4-fluoroamphetamine (4-F), DOB / 2C-B (4-bromo), "
            "mescaline (4-methoxy position)."
        ),
        "legal_reference": _LEGAL_REF,
    },
]


# ---------------------------------------------------------------------------
# EXCLUSIONS
# ---------------------------------------------------------------------------
# The Act explicitly carves out methoxyphenamine from the generic
# phenethylamine definition.  Methoxyphenamine (2-methoxyphenyl-
# 1-methylaminopropane, PubChem CID 4117) is a sympathomimetic
# bronchodilator.  It structurally matches the ring-substituted
# phenethylamine scaffold (2-methoxy ring substitution, α-methyl,
# N-methyl) but is excluded by name in the statute.
#
# In the classification pipeline, methoxyphenamine will MATCH the SMARTS
# patterns above (because it IS a ring-substituted phenethylamine), so the
# exclusion must be checked AFTER pattern matching to remove it from the
# results — mirroring the legal structure "any substance (not being
# methoxyphenamine) structurally derived from…".
# ---------------------------------------------------------------------------

EXCLUSIONS: list[dict] = [
    {
        "name": "methoxyphenamine",
        "smiles": "CNC(C)Cc1ccccc1OC",
        "reason": (
            "Explicitly excluded from the phenethylamine generic "
            "definition under the Misuse of Drugs Act 1977"
        ),
    },
]


def get_patterns() -> list[dict]:
    """Return a copy of all phenethylamine SMARTS inclusion patterns."""
    return list(PATTERNS)


def get_exclusions() -> list[dict]:
    """Return a copy of all phenethylamine exclusion entries."""
    return list(EXCLUSIONS)
