"""
engine.substituents — aromatic ring substituent identification.

Detects and classifies substituents on the phenethylamine aromatic ring,
identifying their position (ortho/meta/para relative to the ethylamine
chain) and chemical type, and flags whether each is a qualifying
substituent under Ireland's Misuse of Drugs Act 1977 generic clause
(alkyl, alkoxy, alkylenedioxy, or halide).

Ring alkyl and alkoxy groups qualify only when they are pure alkyl
(CₙH₂ₙ₊₁), the same rule used for N-alkyl. Other groups are named and
marked non-qualifying.
"""

from __future__ import annotations

from rdkit import Chem

from engine.chem_utils import is_alkyl


# ---------------------------------------------------------------------------
# Alkylenedioxy bridge rules — authors may change these constants
# ---------------------------------------------------------------------------
# An alkylenedioxy bridge is a ring fused to the target benzene at two
# adjacent carbons, whose other atoms are O–(C)n–O with n ≥ 1.
# Bridge carbons may carry alkyl substituents when the flag below is True.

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

_HALOGENS = {9, 17, 35, 53}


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
    """Return True if *ring_atom_idx* is a fusion junction.

    A ring atom is a junction only when it belongs to more than one
    ring.  A separate cyclopropyl or phenyl substituent is not a fused
    ring.  Alkylenedioxy bridges are handled separately and those
    junction atoms are skipped before this function is called.
    """
    del target_ring
    return mol.GetRingInfo().NumAtomRings(ring_atom_idx) > 1


def _substituent_atoms(mol: Chem.Mol, start_idx: int, stop_idx: int) -> set[int]:
    """Return atoms reachable from *start_idx* without crossing *stop_idx*."""
    atoms: set[int] = set()
    visited = {stop_idx}
    stack = [start_idx]
    while stack:
        idx = stack.pop()
        if idx in visited:
            continue
        visited.add(idx)
        atoms.add(idx)
        for nbr in mol.GetAtomWithIdx(idx).GetNeighbors():
            nbr_idx = nbr.GetIdx()
            if nbr_idx not in visited:
                stack.append(nbr_idx)
    return atoms


def _group_features(mol: Chem.Mol, atoms: set[int]) -> dict[str, bool]:
    """Structural features used to name a non-qualifying ring group."""
    has_aromatic = False
    has_halogen = False
    has_alkene = False
    has_alkyne = False
    has_nonaromatic_ring = False
    for idx in atoms:
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetIsAromatic():
            has_aromatic = True
        if atom.GetAtomicNum() in _HALOGENS:
            has_halogen = True
        if atom.IsInRing() and not atom.GetIsAromatic():
            has_nonaromatic_ring = True
        for bond in atom.GetBonds():
            begin = bond.GetBeginAtomIdx()
            end = bond.GetEndAtomIdx()
            if begin not in atoms or end not in atoms:
                continue
            begin_atom = mol.GetAtomWithIdx(begin)
            end_atom = mol.GetAtomWithIdx(end)
            if begin_atom.GetAtomicNum() != 6 or end_atom.GetAtomicNum() != 6:
                continue
            if bond.GetBondType() == Chem.BondType.DOUBLE:
                has_alkene = True
            elif bond.GetBondType() == Chem.BondType.TRIPLE:
                has_alkyne = True
    return {
        "aromatic": has_aromatic,
        "halogen": has_halogen,
        "alkene": has_alkene,
        "alkyne": has_alkyne,
        "nonaromatic_ring": has_nonaromatic_ring,
    }


def _named_group(label: str) -> dict:
    return {"type": label, "detail": label, "qualifying": False}


def _classify_oxygen_group(
    mol: Chem.Mol,
    ring_atom_idx: int,
    oxygen_idx: int,
) -> dict:
    """Classify a ring–O substituent as pure alkoxy or a named group."""
    oxygen = mol.GetAtomWithIdx(oxygen_idx)
    others = [
        nbr for nbr in oxygen.GetNeighbors() if nbr.GetIdx() != ring_atom_idx
    ]
    if len(others) == 1 and others[0].GetAtomicNum() == 6:
        carbon_idx = others[0].GetIdx()
        _length, is_pure_alkyl = is_alkyl(mol, carbon_idx, oxygen_idx)
        if is_pure_alkyl:
            return {"type": "alkoxy", "detail": "alkoxy", "qualifying": True}

    atoms = _substituent_atoms(mol, oxygen_idx, ring_atom_idx)
    features = _group_features(mol, atoms)
    aromatic_direct = any(nbr.GetIsAromatic() for nbr in others)
    ring_direct = any(
        nbr.IsInRing() and not nbr.GetIsAromatic() for nbr in others
    )

    if aromatic_direct:
        return _named_group("aryloxy")
    if features["aromatic"]:
        return _named_group("arylalkoxy")
    if features["halogen"]:
        return _named_group("haloalkoxy")
    if features["alkene"]:
        return _named_group("alkenyloxy")
    if features["alkyne"]:
        return _named_group("alkynyloxy")
    if features["nonaromatic_ring"]:
        if ring_direct:
            return _named_group("cycloalkoxy")
        return _named_group("cycloalkylalkoxy")
    return _named_group("substituted alkoxy")


def _classify_carbon_group(
    mol: Chem.Mol,
    ring_atom_idx: int,
    carbon_idx: int,
) -> dict:
    """Classify a ring–C substituent as pure alkyl or a named group."""
    _length, is_pure_alkyl = is_alkyl(mol, carbon_idx, ring_atom_idx)
    if is_pure_alkyl:
        return {"type": "alkyl", "detail": "alkyl", "qualifying": True}

    atoms = _substituent_atoms(mol, carbon_idx, ring_atom_idx)
    features = _group_features(mol, atoms)
    carbon = mol.GetAtomWithIdx(carbon_idx)
    aromatic_direct = carbon.GetIsAromatic()
    ring_direct = carbon.IsInRing() and not carbon.GetIsAromatic()

    if aromatic_direct:
        return _named_group("aryl")
    if features["aromatic"]:
        return _named_group("arylalkyl")
    if features["halogen"]:
        return _named_group("haloalkyl")
    if features["alkene"]:
        return _named_group("alkenyl")
    if features["alkyne"]:
        return _named_group("alkynyl")
    if features["nonaromatic_ring"]:
        if ring_direct:
            return _named_group("cycloalkyl")
        return _named_group("cycloalkylalkyl")
    return _named_group("substituted alkyl")


def classify_substituent(
    mol: Chem.Mol,
    ring_atom_idx: int,
    target_ring: set[int] | None = None,
) -> dict:
    """Identify the substituent attached to the given aromatic carbon.

    Runs each named pattern in priority order and returns the first
    match.  Alkylenedioxy bridges are detected separately and those ring
    atoms are skipped before this function is called.

    If *target_ring* is provided, a fused-ring check runs before the
    SMARTS scan: a ring atom that belongs to more than one ring is
    classified as ``fused_ring`` (non-qualifying).

    Remaining oxygen and carbon attachments are classified with the
    pure-alkyl rule.  Impure groups are named and marked non-qualifying.
    """
    # --- Fused-ring check (before SMARTS) ---
    if target_ring is not None and _is_fused_ring_junction(
        mol, ring_atom_idx, target_ring,
    ):
        return {"type": "fused_ring", "detail": "fused ring", "qualifying": False}

    for pat, query in _COMPILED_PATTERNS:
        for match in mol.GetSubstructMatches(query):
            if match[0] == ring_atom_idx:
                return {
                    "type": pat["type"],
                    "detail": pat["detail"],
                    "qualifying": pat["qualifying"],
                }

    atom = mol.GetAtomWithIdx(ring_atom_idx)
    for nbr in atom.GetNeighbors():
        nbr_idx = nbr.GetIdx()
        if target_ring is not None and nbr_idx in target_ring:
            continue
        if target_ring is None and nbr.GetIsAromatic() and nbr.GetAtomicNum() == 6:
            continue
        if nbr.GetAtomicNum() == 8:
            return _classify_oxygen_group(mol, ring_atom_idx, nbr_idx)
        if nbr.GetAtomicNum() == 6:
            return _classify_carbon_group(mol, ring_atom_idx, nbr_idx)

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
    if n_carbons == 4:
        return "butylenedioxy"
    return "alkylenedioxy"


def _bridge_path(
    mol: Chem.Mol,
    fused_ring: tuple[int, ...] | list[int],
    start: int,
    end: int,
) -> list[int] | None:
    """Return the atoms of *fused_ring* between adjacent *start* and *end*.

    The walk stops if it leaves the ring, branches, or would visit more
    atoms than the ring contains, so it always terminates.
    """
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
    seen = {start, end}
    prev = start
    current = step_candidates[0]
    while current != end:
        if current in seen:
            return None
        seen.add(current)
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
        if len(path) > len(ring_set):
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
        if not ALLOW_ALKYL_SUBSTITUENTS_ON_ALKYLENEDIOXY_BRIDGE:
            return False, False
        _length, is_pure_alkyl = is_alkyl(mol, nbr_idx, carbon_idx)
        if not is_pure_alkyl:
            return False, False
        substituted = True
    return True, substituted


def find_alkylenedioxy_bridges(
    mol: Chem.Mol,
    target_ring: tuple[int, ...] | list[int] | set[int],
) -> list[dict]:
    """Find alkylenedioxy bridges fused to *target_ring*.

    A bridge is a ring fused to the target benzene at two adjacent ring
    carbons, whose remaining atoms are, in order, an oxygen, then one or
    more saturated non-aromatic carbons, then an oxygen.  Bridge carbons
    may carry alkyl substituents when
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
        if len(carbons) < 1:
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
