"""Check source measurements before constructing any candidate Lewis structure.

Indices in reported XYZ and SMILES observations are separately one-based.
These screens flag scope conflicts. They do not assign bonds or atomic charges.
"""

import math
import re
from collections import Counter
from itertools import combinations
from typing import TYPE_CHECKING

from rdkit import Chem, rdBase

if not TYPE_CHECKING and __package__:
    from .spin_inputs import SOURCES
else:
    from spin_inputs import SOURCES

Screen = tuple[str, str, dict]
_TABLE = Chem.GetPeriodicTable()
_METALS = {
    _TABLE.GetElementSymbol(z)
    for z in (*range(21, 31), *range(39, 49), 57, *range(71, 81))
}
_SPIN_KEYS = {
    "source",
    "data_doi",
    "archive_sha256",
    "archive_member",
    "table_sha256",
    "refcode",
    "total_charge",
    "multiplicity",
    "source_xyz_sha256",
    "input_xyz_sha256",
    "source_h_histogram",
    "input_h_histogram",
}


def _valid_histogram(counts: dict) -> bool:
    return bool(counts) and all(
        re.fullmatch(r"[A-Z][a-z]?:\d+", key) and isinstance(value, int) and value > 0
        for key, value in counts.items()
    )


def primary_spin(row: dict) -> dict:
    """Verify the source identity and input binding of the published observations."""
    data = row.get("primary_spin") or {}
    if not data:
        return {}
    if set(data) != {"records"} or not data["records"]:
        raise ValueError(f"Malformed spin observations for {row['id']}")
    for item in data["records"]:
        source = SOURCES.get(item.get("source"))
        if (
            set(item) != _SPIN_KEYS
            or source is None
            or item["data_doi"] != source.doi
            or item["archive_sha256"] != source.archive_sha256
            or item["table_sha256"] != source.table_sha256
            or item["archive_member"] != f"{source.directory}/{row['id']}.xyz"
            or item["refcode"] != row["id"]
            or item["total_charge"] != row["charge"]
            or item["multiplicity"] < 1
            or not _valid_histogram(item["source_h_histogram"])
            or not _valid_histogram(item["input_h_histogram"])
            or not re.fullmatch(r"[a-f0-9]{64}", item["source_xyz_sha256"])
            or not re.fullmatch(r"[a-f0-9]{64}", item["input_xyz_sha256"])
            or ("xyz_sha256" in row and item["input_xyz_sha256"] != row["xyz_sha256"])
        ):
            raise ValueError(f"Spin source mismatch for {row['id']}")
    return data


def _spin(row: dict) -> Screen | None:
    records = primary_spin(row).get("records", [])
    reported = {item["multiplicity"] for item in records}
    expected = int(row["multiplicity"])
    if not reported - {expected}:
        return None
    matching = all(
        item["source_h_histogram"] == item["input_h_histogram"] for item in records
    )
    detail = {
        "input_multiplicity": expected,
        "archive_multiplicities": sorted(reported),
        "hydrogen_histograms_match": matching,
    }
    # A published multiplicity mismatch does not establish the ground state
    # at the exact input coordinates.
    if matching and len(reported) == 1:
        return "excluded", "spin_mismatch", detail
    return "pending", "spin_review", detail


def _csd_mol(source: dict) -> Chem.Mol | None:
    smiles = source.get("smiles_csd_api")
    if not smiles:
        return None
    params = Chem.SmilesParserParams()
    params.sanitize = False  # type: ignore[assignment]
    params.removeHs = False  # type: ignore[assignment]
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles, params)
        if mol is not None:
            mol.UpdatePropertyCache(strict=False)
    return mol


def _hydrogen(counts: Counter[str], charge: int, source: dict) -> Screen | None:
    """Require matching heavy-atom inventory and charge in the heaviest fragment."""
    formula = (source.get("formula_heaviest_fragment") or "").strip()
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d+ *)+(?:\d*[+-])?", formula):
        return None
    sign = re.fullmatch(r"(\d*)([+-])", formula.split()[-1])
    q = int(sign[2] + (sign[1] or "1")) if sign else 0
    ref = Counter({k: int(v) for k, v in re.findall(r"([A-Z][a-z]?)(\d+)", formula)})
    missing = ref["H"] - counts["H"]
    if q != charge or missing <= 0 or counts + Counter(H=missing) != ref:
        return None
    detail: dict = {
        "formula_heaviest_fragment": formula,
        "xyz_h": counts["H"],
        "missing_h": missing,
    }
    mol = _csd_mol(source)
    if mol is not None:
        inventory = Counter(a.GetSymbol() for a in mol.GetAtoms())
        inventory["H"] += sum(a.GetTotalNumHs() for a in mol.GetAtoms())
        detail["smiles_h"] = inventory["H"]
        detail["smiles_charge"] = Chem.GetFormalCharge(mol)
    # The same-ID formula fixes the H inventory. The SMILES parser can
    # infer a different number of implicit H at a coordinated atom.
    return "excluded", "missing_input_hydrogen", detail


def _csd_bridges(source: dict, counts: Counter[str]) -> list[dict]:
    """Require the same heavy-atom inventory before checking explicit H bridges."""
    mol = _csd_mol(source)
    if mol is None:
        return []
    heavy = Counter(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() != 1)
    if heavy != counts - Counter(H=counts["H"]):
        return []
    bridges = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        partners = [a.GetSymbol() for a in atom.GetNeighbors()]
        if partners.count("B") >= 2 or (
            "B" in partners and _METALS.intersection(partners)
        ):
            bridges.append(
                {"smiles_h_index": atom.GetIdx() + 1, "smiles_neighbors": partners}
            )
    return bridges


def _boron(atoms: list[list[str]], source: dict, counts: Counter[str]) -> Screen | None:
    pos = [tuple(map(float, a[1:])) for a in atoms]
    elements = [a[0] for a in atoms]
    boron = [i for i, s in enumerate(elements) if s == "B"]
    # A cage witness needs two triangular faces sharing a B–B edge.
    # Isolated B atoms, B–B pairs and individual three-rings do not suffice.
    near = {
        i: {
            j
            for j, s in enumerate(elements)
            if s in ("B", "C") and i != j and math.dist(pos[i], pos[j]) <= 2.05
        }
        for i in boron
    }
    for i, j in combinations(boron, 2):
        common = sorted(near[i] & near[j])
        if j in near[i] and len(common) >= 2:
            return (
                "excluded",
                "boron_cage",
                {
                    "xyz_bb_edge": [i + 1, j + 1],
                    "xyz_shared_neighbors": [k + 1 for k in common],
                    "cutoff_A": 2.05,
                },
            )
    bridges = _csd_bridges(source, counts)
    if not bridges:
        return None
    for h, s in enumerate(elements):
        if s != "H":
            continue
        near_partners = []
        for j, element in enumerate(elements):
            if element == "B":
                limit = 1.70
            elif element in _METALS:
                limit = _TABLE.GetRcovalent(element) + 0.85
            else:
                continue
            if math.dist(pos[h], pos[j]) <= limit:
                near_partners.append(j)
        for a, b in combinations(near_partners, 2):
            partners = Counter((elements[a], elements[b]))
            if not partners["B"]:
                continue
            for explicit in bridges:
                if partners <= Counter(explicit["smiles_neighbors"]):
                    return (
                        "excluded",
                        "boron_hydrogen_bridge",
                        explicit
                        | {
                            "xyz_indices": [a + 1, h + 1, b + 1],
                            "distances_A": [math.dist(pos[k], pos[h]) for k in (a, b)],
                        },
                    )
    return "pending", "boron_bridge_review", bridges[0]


def screen(row: dict, atoms: list[list[str]], source: dict | None) -> Screen | None:
    """Return one reproducible reason, prioritizing exclusions over open questions."""
    counts = Counter(a[0] for a in atoms)
    source = source or {}
    checks = [
        _hydrogen(counts, int(row["charge"]), source),
        _boron(atoms, source, counts) if counts["B"] else None,
        _spin(row),
    ]
    for status in ("excluded", "pending"):
        for result in checks:
            if result and result[0] == status:
                return result
    return None
