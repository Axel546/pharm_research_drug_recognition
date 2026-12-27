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
# Alkylenedioxy bridge rules — authors may change these constants
# ---------------------------------------------------------------------------
# An alkylenedioxy bridge is a ring fused to the target benzene at two
# adjacent carbons, whose other atoms are O–(C)n–O with n in 1..MAX.
# Bridge carbons may carry alkyl substituents when the flag below is True.

MAX_ALKYLENEDIOXY_BRIDGE_CARBONS = 3
ALLOW_ALKYL_SUBSTITUENTS_ON_ALKYLENEDIOXY_BRIDGE = True


# ---------------------------------------------------------------------------
# Substituent SMARTS — alkylenedioxy bridges are detected separately
# ---------------------------------------------------------------------------

SUBSTITUENT_PATTERNS: list[dict] = [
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
    {
        "type": "alkylthio",
        "smarts": "[c][SX2][CX4]",
        "detail": "alkylthio",
        "qualifying": False,
    },
    {
        "type": "arylthio",
        "smarts": "[c][SX2][c]",
        "detail": "arylthio",
        "qualifying": False,
    },
    {
        "type": "alkylsulfinyl",
        "smarts": "[c][SX3](=O)[#6]",
        "detail": "alkylsulfinyl",
        "qualifying": False,
    },
    {
        "type": "alkylselanyl",
        "smarts": "[c][Se][CX4]",
        "detail": "alkylselanyl",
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


def _bridge_label(n_carbons: int, substituted: bool) -> str:
    """Human-readable label for an alkylenedioxy bridge."""
    if substituted:
        return "alkylenedioxy (substituted)"
    if n_carbons == 1:
        return "methylenedioxy"
    if n_carbons == 2:
        return "ethylenedioxy"
    if n_carbons == 3:
        return "propylenedioxy"
    return "alkylenedioxy"


def _bridge_path(
    mol: Chem.Mol,
    fused_ring: tuple[int, ...] | list[int],
    start: int,
    end: int,
) -> list[int] | None:
    """Return the atoms of *fused_ring* between adjacent *start* and *end*."""
    ring_set = set(fused_ring)
    start_atom = mol.GetAtomWithIdx(start)
    step_candidates = [
        nbr.GetIdx()
        for nbr in start_atom.GetNeighbors()
        if nbr.GetIdx() in ring_set and nbr.GetIdx() != end
    ]
    if len(step_candidates) != 1:
        return None

    path: list[int] = []
    prev = start
    current = step_candidates[0]
    while current != end:
        path.append(current)
        next_atoms = [
            nbr.GetIdx()
            for nbr in mol.GetAtomWithIdx(current).GetNeighbors()
            if nbr.GetIdx() in ring_set and nbr.GetIdx() != prev
        ]
        if len(next_atoms) != 1:
            return None
        prev = current
        current = next_atoms[0]
        if len(path) > MAX_ALKYLENEDIOXY_BRIDGE_CARBONS + 2:
            return None
    return path


def _bridge_carbon_ok(mol: Chem.Mol, carbon_idx: int, bridge_ring: set[int]) -> tuple[bool, bool]:
    """Return (accepted, substituted) for one bridge carbon."""
    atom = mol.GetAtomWithIdx(carbon_idx)
    if atom.GetAtomicNum() != 6:
        return False, False
    if atom.GetIsAromatic():
        return False, False
    if atom.GetHybridization() != Chem.rdchem.HybridizationType.SP3:
        return False, False

    substituted = False
    for nbr in atom.GetNeighbors():
        nbr_idx = nbr.GetIdx()
        if nbr_idx in bridge_ring:
            continue
        if nbr.GetAtomicNum() == 1:
            continue
        if nbr.GetAtomicNum() != 6:
            return False, False
        if nbr.GetIsAromatic():
            return False, False
        if nbr.GetHybridization() != Chem.rdchem.HybridizationType.SP3:
            return False, False
        if not ALLOW_ALKYL_SUBSTITUENTS_ON_ALKYLENEDIOXY_BRIDGE:
            return False, False
        substituted = True
    return True, substituted


def find_alkylenedioxy_bridges(
    mol: Chem.Mol,
    target_ring: tuple[int, ...] | list[int] | set[int],
) -> list[dict]:
    """Find alkylenedioxy bridges fused to *target_ring*.

    A bridge is a ring fused to the target benzene at two adjacent ring
    carbons, whose remaining atoms are, in order, an oxygen, then 1–
    MAX_ALKYLENEDIOXY_BRIDGE_CARBONS saturated non-aromatic carbons, then
    an oxygen.  Bridge carbons may carry alkyl substituents when
    ALLOW_ALKYL_SUBSTITUENTS_ON_ALKYLENEDIOXY_BRIDGE is True, but never
    heteroatoms.

    Each returned dict has keys:
        ring_atoms, shared_atoms, bridge_carbons, n_carbons,
        substituted, detail
    """
    target_set = set(target_ring)
    bridges: list[dict] = []

    for other_ring in mol.GetRingInfo().AtomRings():
        other_set = set(other_ring)
        shared = target_set & other_set
        if len(shared) != 2:
            continue
        c1, c2 = tuple(shared)
        if mol.GetBondBetweenAtoms(c1, c2) is None:
            continue

        path = _bridge_path(mol, other_ring, c1, c2)
        if path is None or len(path) < 3:
            continue

        first, last = path[0], path[-1]
        carbons = path[1:-1]
        if mol.GetAtomWithIdx(first).GetAtomicNum() != 8:
            continue
        if mol.GetAtomWithIdx(last).GetAtomicNum() != 8:
            continue
        if not (1 <= len(carbons) <= MAX_ALKYLENEDIOXY_BRIDGE_CARBONS):
            continue

        substituted = False
        carbons_ok = True
        for carbon_idx in carbons:
            ok, is_sub = _bridge_carbon_ok(mol, carbon_idx, other_set)
            if not ok:
                carbons_ok = False
                break
            substituted = substituted or is_sub
        if not carbons_ok:
            continue

        bridges.append({
            "ring_atoms": other_set,
            "shared_atoms": {c1, c2},
            "bridge_carbons": carbons,
            "n_carbons": len(carbons),
            "substituted": substituted,
            "detail": _bridge_label(len(carbons), substituted),
        })

    return bridges


def _detect_alkylenedioxy(
    mol: Chem.Mol,
    ring_set: set[int],
    chain_idx: int,
) -> tuple[list[dict], set[int]]:
    """Detect alkylenedioxy bridges and return (entries, covered_atoms)."""
    results: list[dict] = []
    covered: set[int] = set()

    for bridge in find_alkylenedioxy_bridges(mol, ring_set):
        c1, c2 = tuple(bridge["shared_atoms"])
        covered.update(bridge["shared_atoms"])
        closer = c1 if (
            len(Chem.GetShortestPath(mol, chain_idx, c1))
            <= len(Chem.GetShortestPath(mol, chain_idx, c2))
        ) else c2
        results.append({
            "position": get_ring_position(mol, closer, chain_idx),
            "type": "alkylenedioxy",
            "detail": bridge["detail"],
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
