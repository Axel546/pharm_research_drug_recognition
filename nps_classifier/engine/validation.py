"""
engine.validation — post-match legislative validation layer.

Four constraints from Ireland's Misuse of Drugs Act 1977 that are checked
AFTER SMARTS pattern matching and substituent analysis:

1. Fused rings — the target benzene must not be fused to any ring other
   than an alkylenedioxy bridge.  Non-alkylenedioxy fused rings are
   bivalent and fall outside the generic clause.

2. Qualifying ring substituents — at least one must be alkyl, alkoxy,
   alkylenedioxy, or halide.  Non-qualifying substituents alone (hydroxyl,
   fused ring junctions) do not trigger the generic clause.

3. Alpha-carbon substituent — if present, must be methyl (1 C) or ethyl
   (2 C) only.  The Act's six parent backbones do not include propyl or
   longer alpha-substituents.

4. Nitrogen substituent — if present (secondary amine), must be a pure
   N-alkyl chain (CnH2n+1).  N-benzyl, N-acyl, and other non-alkyl
   groups are not controlled under the phenethylamine clause.
"""

from __future__ import annotations

from rdkit import Chem

from engine.models import MatchResult
from engine.substituents import (
    find_alkylenedioxy_bridges,
    find_chain_attachment,
    _find_target_ring,
)


_CHAIN_QUERY = Chem.MolFromSmarts("[c][CH2][CX4][NX3]")


# ---------------------------------------------------------------------------
# Helper — alkyl group verification (accepts branching)
# ---------------------------------------------------------------------------

def _is_alkyl(
    mol: Chem.Mol,
    start_idx: int,
    prev_idx: int,
) -> tuple[int, bool]:
    """Walk the substituent tree from *start_idx* away from *prev_idx*.

    Returns ``(carbon_count, is_valid)`` where *is_valid* is ``False`` if
    any atom in the substituent is not an acyclic sp3 carbon, or has bonds
    to heteroatoms or aromatic atoms.  Branched saturated chains (isopropyl,
    tert-butyl, sec-butyl, etc.) are accepted — alkyl is CnH2n+1.
    """
    total = 0
    visited = {prev_idx}
    stack = [start_idx]

    while stack:
        idx = stack.pop()
        if idx in visited:
            continue
        visited.add(idx)

        atom = mol.GetAtomWithIdx(idx)

        if atom.GetAtomicNum() != 6:
            return total, False
        if atom.GetIsAromatic():
            return total, False
        if atom.GetHybridization() != Chem.rdchem.HybridizationType.SP3:
            return total, False
        if atom.IsInRing():
            return total, False

        total += 1

        for nbr in atom.GetNeighbors():
            nbr_idx = nbr.GetIdx()
            if nbr_idx in visited:
                continue
            if nbr.GetAtomicNum() != 6:
                return total, False
            if nbr.GetIsAromatic():
                return total, False
            stack.append(nbr_idx)

    return total, True


# ---------------------------------------------------------------------------
# Fix 1 — Qualifying ring substituents
# ---------------------------------------------------------------------------

def validate_qualifying_substituents(
    mol: Chem.Mol,
    result: MatchResult,
) -> MatchResult:
    """Require at least one qualifying ring substituent.

    The Act controls ring substitution by alkyl, alkoxy, alkylenedioxy, or
    halide — "whether or not further substituted in the ring by one or more
    other univalent substituents."  Fused rings (non-alkylenedioxy) bond at
    TWO positions and are therefore not univalent.  Hydroxyl alone is also
    non-qualifying.
    """
    if not result.ring_substituents or not any(
        s.get("qualifying", False) for s in result.ring_substituents
    ):
        result.matched = False
        result.rejection_reasons.append(
            "No qualifying ring substituent found — the Act requires "
            "substitution by alkyl, alkoxy, alkylenedioxy, or halide"
        )
    return result


# ---------------------------------------------------------------------------
# Fix 2 — Alpha-carbon substituent length
# ---------------------------------------------------------------------------

def validate_alpha_carbon(
    mol: Chem.Mol,
    result: MatchResult,
) -> MatchResult:
    """Verify any alpha-carbon substituent is methyl (1 C) or ethyl (2 C).

    The Act's six parent backbones specify only alpha-methyl (amphetamine)
    and alpha-ethyl variants.  Propyl or longer at the alpha position is
    not controlled.
    """
    match = mol.GetSubstructMatch(_CHAIN_QUERY)
    if not match:
        return result

    alpha_idx = match[2]
    ch2_idx = match[1]
    n_idx = match[3]
    alpha_atom = mol.GetAtomWithIdx(alpha_idx)

    if alpha_atom.GetTotalNumHs() >= 2:
        return result

    sub_indices = [
        nbr.GetIdx()
        for nbr in alpha_atom.GetNeighbors()
        if nbr.GetIdx() not in (ch2_idx, n_idx)
    ]
    if not sub_indices:
        return result

    chain_len, is_valid = _is_alkyl(mol, sub_indices[0], alpha_idx)

    if not is_valid:
        result.matched = False
        result.rejection_reasons.append(
            "Alpha-carbon substituent is not a pure alkyl group"
        )
    elif chain_len > 2:
        result.matched = False
        result.rejection_reasons.append(
            f"Alpha-carbon substituent has {chain_len} carbons — "
            "the Act permits only methyl (1) or ethyl (2)"
        )

    return result


# ---------------------------------------------------------------------------
# Fix 3 — Nitrogen substituent must be alkyl
# ---------------------------------------------------------------------------

def validate_nitrogen(
    mol: Chem.Mol,
    result: MatchResult,
) -> MatchResult:
    """Verify any nitrogen substituent is a pure N-alkyl group.

    The Act specifies "N-alkyl" — one alkyl group (CnH2n+1) on the
    nitrogen.  N-benzyl (e.g. NBOMe compounds), N-acyl, or other non-alkyl
    substituents are not controlled under the phenethylamine clause.
    """
    match = mol.GetSubstructMatch(_CHAIN_QUERY)
    if not match:
        return result

    n_idx = match[3]
    alpha_idx = match[2]
    n_atom = mol.GetAtomWithIdx(n_idx)

    if n_atom.GetTotalNumHs() >= 2:
        return result

    sub_indices = [
        nbr.GetIdx()
        for nbr in n_atom.GetNeighbors()
        if nbr.GetIdx() != alpha_idx
    ]
    if not sub_indices:
        return result

    _chain_len, is_valid = _is_alkyl(mol, sub_indices[0], n_idx)

    if not is_valid:
        result.matched = False
        result.rejection_reasons.append(
            "Nitrogen substituent is not a pure alkyl group — "
            "the Act requires N-alkyl (CnH2n+1), not N-benzyl, "
            "N-acyl, etc."
        )

    return result


# ---------------------------------------------------------------------------
# Fix 4 — No non-alkylenedioxy fused rings
# ---------------------------------------------------------------------------

def validate_no_fused_rings(
    mol: Chem.Mol,
    result: MatchResult,
) -> MatchResult:
    """Reject molecules whose phenyl ring is fused with a non-alkylenedioxy ring.

    The Act controls phenethylamines "substituted in the ring" by one or
    more *univalent* substituents.  A fused ring bonds at TWO positions
    on the aromatic ring and is therefore bivalent — only the
    alkylenedioxy bridge is explicitly included.  Fused carbocyclic rings
    (indane, tetralin, norbornane), dihydrobenzofurans, and fused
    aromatic rings (naphthalene) fall outside the generic clause.
    """
    chain_idx = find_chain_attachment(mol)
    if chain_idx is None:
        return result

    target_ring = _find_target_ring(mol, chain_idx)
    if target_ring is None:
        return result

    target_set = set(target_ring)

    bridge_rings = {
        frozenset(bridge["ring_atoms"])
        for bridge in find_alkylenedioxy_bridges(mol, target_ring)
    }

    # Check every other ring in the molecule for fusion with the target
    ring_info = mol.GetRingInfo()
    for other_ring in ring_info.AtomRings():
        other_set = set(other_ring)
        if other_set == target_set:
            continue                       # same ring

        shared = target_set & other_set
        if len(shared) < 2:
            continue                       # not fused (need ≥2 shared atoms)

        if frozenset(other_set) in bridge_rings:
            continue                       # permitted alkylenedioxy bridge

        result.matched = False
        result.rejection_reasons.append(
            "The aromatic ring is fused with a non-alkylenedioxy ring — "
            "fused rings are bivalent and fall outside the Act's "
            "requirement for univalent ring substitution. Only an "
            "alkylenedioxy bridge (oxygen–carbon chain–oxygen, such as "
            "methylenedioxy or ethylenedioxy) is permitted; other fused "
            "rings, including –S–CH2–O– bridges, are not."
        )
        return result

    return result
