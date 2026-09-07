"""
engine.substituents — aromatic ring substituent identification.

Detects and classifies substituents on the phenethylamine aromatic ring,
identifying their position (ortho/meta/para relative to the ethylamine
chain) and chemical type, and flags whether each is a qualifying
substituent under Ireland's Misuse of Drugs Act 1977 generic clause
(alkyl, alkoxy, alkylenedioxy, or halide).
"""

from __future__ import annotations

from rdkit import Chem


# ---------------------------------------------------------------------------
# Substituent SMARTS — order matters (alkylenedioxy before alkoxy)
# ---------------------------------------------------------------------------

SUBSTITUENT_PATTERNS: list[dict] = [
    {
        "type": "alkylenedioxy",
        "smarts": "[c]1[c][OX2][CH2][OX2]1",
        "detail": "methylenedioxy",
        "qualifying": True,
    },
    {
        "type": "halide",
        "smarts": "[c][F]",
        "detail": "fluorine",
        "qualifying": True,
    },
    {
        "type": "halide",
        "smarts": "[c][Cl]",
        "detail": "chlorine",
        "qualifying": True,
    },
    {
        "type": "halide",
        "smarts": "[c][Br]",
        "detail": "bromine",
        "qualifying": True,
    },
    {
        "type": "halide",
        "smarts": "[c][I]",
        "detail": "iodine",
        "qualifying": True,
    },
    {
        "type": "alkoxy",
        "smarts": "[c][OX2][CX4]",
        "detail": "alkoxy",
        "qualifying": True,
    },
    {
        "type": "alkyl",
        "smarts": "[c][CX4;!$(C~[!#6;!#1])]",
        "detail": "alkyl",
        "qualifying": True,
    },
    {
        "type": "hydroxyl",
        "smarts": "[c][OX2H]",
        "detail": "hydroxyl",
        "qualifying": False,
    },
    {
        "type": "nitro",
        "smarts": "[c][N+](=O)[O-]",
        "detail": "nitro",
        "qualifying": False,
    },
    {
        "type": "cyano",
        "smarts": "[c]C#N",
        "detail": "cyano",
        "qualifying": False,
    },
    {
        "type": "trifluoromethyl",
        "smarts": "[c]C(F)(F)F",
        "detail": "trifluoromethyl",
        "qualifying": False,
    },
    {
        "type": "amino",
        "smarts": "[c][NX3H2]",
        "detail": "amino",
        "qualifying": False,
    },
]


# Pre-compiled SMARTS queries
_COMPILED_PATTERNS: list[tuple[dict, Chem.Mol]] = []
for _pat in SUBSTITUENT_PATTERNS:
    _q = Chem.MolFromSmarts(_pat["smarts"])
    if _q is not None:
        _COMPILED_PATTERNS.append((_pat, _q))

_CHAIN_QUERY = Chem.MolFromSmarts("[c][CH2][CX4][NX3]")
_DIOXY_QUERY = Chem.MolFromSmarts("[c]1[c][OX2][CH2][OX2]1")


# ---------------------------------------------------------------------------
# Chain attachment detection
# ---------------------------------------------------------------------------

def find_chain_attachment(mol: Chem.Mol) -> int | None:
    """Find the aromatic carbon bonded to the benzylic CH2.

    Returns the atom index, or ``None`` if no phenethylamine chain is found.
    """
    match = mol.GetSubstructMatch(_CHAIN_QUERY)
    if not match:
        return None
    return match[0]


# ---------------------------------------------------------------------------
# Ring position determination
# ---------------------------------------------------------------------------

def get_ring_position(
    mol: Chem.Mol,
    ring_atom_idx: int,
    chain_attachment_idx: int,
) -> str:
    """Classify position as ortho (1 bond), meta (2), or para (3).

    Uses shortest-path distance through the molecular graph.  For a
    6-membered aromatic ring this always traverses ring bonds.
    """
    path = Chem.GetShortestPath(mol, chain_attachment_idx, ring_atom_idx)
    dist = len(path) - 1
    if dist <= 1:
        return "ortho"
    if dist == 2:
        return "meta"
    return "para"


# ---------------------------------------------------------------------------
# Per-atom substituent classification
# ---------------------------------------------------------------------------

def _is_fused_ring_junction(
    mol: Chem.Mol,
    ring_atom_idx: int,
    target_ring: set[int],
) -> bool:
    """Return True if *ring_atom_idx* is a junction with a fused ring.

    A junction exists when a neighbour of the ring atom (that is NOT in
    the target aromatic ring) is itself in another ring.  Alkylenedioxy
    bridges are excluded because they are handled separately.
    """
    atom = mol.GetAtomWithIdx(ring_atom_idx)
    for nbr in atom.GetNeighbors():
        nbr_idx = nbr.GetIdx()
        if nbr_idx in target_ring:
            continue
        if nbr.IsInRing():
            return True
    return False


def classify_substituent(
    mol: Chem.Mol,
    ring_atom_idx: int,
    target_ring: set[int] | None = None,
) -> dict:
    """Identify the substituent attached to the given aromatic carbon.

    Runs each pattern in priority order and returns the first match.
    Alkylenedioxy is checked first so its oxygens aren't mis-classified
    as simple alkoxy.

    If *target_ring* is provided, a fused-ring check runs before the
    SMARTS scan: when the substituent neighbour is itself in a ring the
    atom is classified as ``fused_ring`` (non-qualifying) rather than
    being mis-classified as ``alkyl``.
    """
    # --- Fused-ring check (before SMARTS) ---
    if target_ring is not None and _is_fused_ring_junction(
        mol, ring_atom_idx, target_ring,
    ):
        return {"type": "fused_ring", "detail": "fused ring", "qualifying": False}

    for pat, query in _COMPILED_PATTERNS:
        for match in mol.GetSubstructMatches(query):
            if pat["type"] == "alkylenedioxy":
                if ring_atom_idx in (match[0], match[1]):
                    return {
                        "type": pat["type"],
                        "detail": pat["detail"],
                        "qualifying": pat["qualifying"],
                    }
            else:
                if match[0] == ring_atom_idx:
                    return {
                        "type": pat["type"],
                        "detail": pat["detail"],
                        "qualifying": pat["qualifying"],
                    }
    return {"type": "unknown", "detail": "unknown", "qualifying": False}


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------

def _find_target_ring(
    mol: Chem.Mol,
    chain_idx: int,
) -> tuple | None:
    """Return the 6-membered aromatic ring containing *chain_idx*."""
    for ring in mol.GetRingInfo().AtomRings():
        if chain_idx in ring and len(ring) == 6:
            if all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in ring):
                return ring
    return None


def _detect_alkylenedioxy(
    mol: Chem.Mol,
    ring_set: set[int],
    chain_idx: int,
) -> tuple[list[dict], set[int]]:
    """Detect alkylenedioxy bridges and return (entries, covered_atoms)."""
    results: list[dict] = []
    covered: set[int] = set()
    if _DIOXY_QUERY is None:
        return results, covered

    for match in mol.GetSubstructMatches(_DIOXY_QUERY):
        c1, c2 = match[0], match[1]
        if c1 not in ring_set or c2 not in ring_set:
            continue
        covered.update((c1, c2))
        closer = c1 if (
            len(Chem.GetShortestPath(mol, chain_idx, c1))
            <= len(Chem.GetShortestPath(mol, chain_idx, c2))
        ) else c2
        results.append({
            "position": get_ring_position(mol, closer, chain_idx),
            "type": "alkylenedioxy",
            "detail": "methylenedioxy",
            "qualifying": True,
        })

    return results, covered


def analyze_ring_substituents(mol: Chem.Mol) -> list[dict]:
    """Identify all aromatic ring substituents and their positions.

    Returns a list of dicts, each with keys ``position``, ``type``,
    ``detail``, and ``qualifying``.  Returns an empty list if no
    phenethylamine chain attachment can be found.
    """
    chain_idx = find_chain_attachment(mol)
    if chain_idx is None:
        return []

    target_ring = _find_target_ring(mol, chain_idx)
    if target_ring is None:
        return []

    ring_set = set(target_ring)
    results, dioxy_atoms = _detect_alkylenedioxy(mol, ring_set, chain_idx)
    skip = dioxy_atoms | {chain_idx}

    for atom_idx in target_ring:
        if atom_idx in skip:
            continue
        if mol.GetAtomWithIdx(atom_idx).GetTotalNumHs() > 0:
            continue

        position = get_ring_position(mol, atom_idx, chain_idx)
        sub_info = classify_substituent(mol, atom_idx, ring_set)
        results.append({"position": position, **sub_info})

    return results
