"""
engine.chem_utils — shared molecular graph helpers.

These walks are used by both substituent analysis and post-match
validation.  Keep the alkyl definition identical for every caller.
"""

from __future__ import annotations

from rdkit import Chem


def is_alkyl(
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
