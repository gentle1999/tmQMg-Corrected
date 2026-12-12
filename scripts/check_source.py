"""Audit retained SDF bond types against same-ID raw CSD API SMILES.

Read both representations without sanitizing or removing H. Positions in
source_to_xyz refer to the original SMILES atoms before H expansion. Check
donor charges and closed-shell ligand valences on every record. Verify the
original order of each metal multiple bond represented by a directed contact.
For inferred records, reconstruct each documented edit.
"""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from typing import TextIO

from rdkit import Chem

_METALS = {*range(21, 31), *range(39, 49), 57, *range(71, 81)}
_BT = Chem.BondType
_PYRIDINE_OXIDE = Chem.MolFromSmarts("[#8]-[nD3]1:c:c:c:c:c:1")
# Independent checks on the written ligand after detaching the metal.
# Keys in each row are covalent bond-order sums. Values are allowed charges.
_SINGLE_DONORS: dict[str, dict[int, tuple[int, ...]]] = {
    "B": {4: (-1,)},
    "C": {1: (-3,), 3: (-1,), 4: (0,)},
    "Si": {3: (-1,), 4: (0,)},
    "N": {1: (-2,), 2: (-1,), 3: (0,)},
    "O": {0: (-2,), 1: (-1,), 2: (0,)},
}
for element in ("F", "Cl", "Br", "I"):
    _SINGLE_DONORS[element] = {0: (-1,), 1: (0,)}
for element in ("P", "As", "Sb"):
    _SINGLE_DONORS[element] = {1: (-2,), 2: (-1,), 3: (0,), 5: (0,)}
for element in ("S", "Se", "Te"):
    _SINGLE_DONORS[element] = {
        0: (-2,),
        1: (-1,),
        2: (0,),
        3: (-1, 1),
        4: (0,),
        5: (-1,),
    }
_MULTIPLE_DONORS = {
    "B": {2: -3},
    "C": {1: -3, 3: -1},
    "Si": {2: -2, 3: -1},
    "N": {0: -3, 1: -2, 2: -1},
    "P": {0: -3, 1: -2, 2: -1},
    "As": {0: -3, 1: -2, 2: -1},
    "O": {0: -2, 1: -1},
    "S": {0: -2, 1: -1},
    "Se": {0: -2, 1: -1},
}
_CONVERSION = {1: "single_to_dative", 2: "double_to_dative", 3: "triple_to_dative"}


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def load_sources(path: Path, digest: str) -> dict[str, tuple[str, dict]]:
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == digest,
        "CSD CSV SHA-256 mismatch",
    )
    sources: dict[str, tuple[str, dict]] = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for number, row in enumerate(csv.DictReader(stream), 2):
            case = row["IDs"]
            require(case not in sources, f"{case}: duplicate CSD record")
            raw = row["smiles_csd_api"]
            sources[case] = (
                raw,
                {
                    "row": number,
                    "field": "smiles_csd_api",
                    "sha256": hashlib.sha256(raw.encode()).hexdigest(),
                    "formula": row["formula_heaviest_fragment"],
                },
            )
    return sources


def xyz_symbols(row: dict, stream: TextIO) -> list[str]:
    count = int(stream.readline())
    info = dict(token.split("=", 1) for token in stream.readline().split())
    case = row["id"]
    require(
        info["id"] == case and int(info["charge"]) == row["charge"],
        f"{case}: XYZ ID or charge mismatch",
    )
    return [stream.readline().split()[0] for _ in range(count)]


def formula_matches(row: dict, symbols: list[str]) -> bool:
    case = row["id"]
    formula = row["csd_input"]["formula"].strip()
    match = re.fullmatch(r"((?:[A-Z][a-z]?\d+ *)+)(?:(\d*)([+-]))?", formula)
    if match is None:
        raise ValueError(f"{case}: unreadable CSD formula {formula!r}")
    q = int(match[3] + (match[2] or "1")) if match[3] else 0
    counts = {s: int(n) for s, n in re.findall(r"([A-Z][a-z]?)(\d+)", match[1])}
    return q == row["charge"] and counts == Counter(symbols)


def check_positions(
    case: str, source: Chem.Mol, positions: list[int], symbols: list[str]
) -> None:
    require(
        isinstance(positions, list)
        and len(positions) == source.GetNumAtoms()
        and all(type(i) is int and 1 <= i <= len(symbols) for i in positions)
        and len(set(positions)) == len(positions)
        and all(
            atom.GetSymbol() == symbols[positions[atom.GetIdx()] - 1]
            for atom in source.GetAtoms()
        )
        and all(i in positions or symbol == "H" for i, symbol in enumerate(symbols, 1)),
        f"{case}: invalid source_to_xyz mapping",
    )


def check_coordination(
    row: dict, target: Chem.Mol, counts: Counter[str]
) -> dict[int, int]:
    """Validate the SDF contacts and return the pre-conversion multiple orders."""
    case = row["id"]
    limits = row["constraints"]
    center = limits["metal"]
    metal = target.GetAtomWithIdx(center - 1)
    require(metal.GetAtomicNum() in _METALS, f"{case}: invalid metal site {center}")
    entries = limits.get("metal_multiples")
    require(
        isinstance(entries, list)
        and all(
            isinstance(entry, list)
            and len(entry) == 2
            and type(entry[0]) is int
            and 1 <= entry[0] <= target.GetNumAtoms()
            and type(entry[1]) is int
            and entry[1] in (2, 3)
            for entry in entries
        )
        and [entry[0] for entry in entries] == sorted({entry[0] for entry in entries}),
        f"{case}: invalid or missing metal_multiples",
    )
    multiples = dict(entries)
    states = row.get("assignment", {}).get("detail", {}).get("ligand_states", [])
    nitrosyls = {tuple(s["atoms"]) for s in states if s["kind"] == "nitrosyl"}
    donors = set()
    carbenes = []
    for contact in metal.GetBonds():
        atom = contact.GetOtherAtom(metal)
        site = atom.GetIdx() + 1
        symbol = atom.GetSymbol()
        bond = contact.GetBondType()
        directed = bond == _BT.DATIVE
        require(
            bond in (_BT.SINGLE, _BT.DOUBLE, _BT.TRIPLE)
            or (directed and contact.GetEndAtomIdx() + 1 == center),
            f"{case}: invalid metal contact at XYZ {site}-{center}",
        )
        if directed:
            donors.add(site)
        valence = sum(
            b.GetBondTypeAsDouble()
            for b in atom.GetBonds()
            if b.GetIdx() != contact.GetIdx()
        )
        charge = atom.GetFormalCharge()
        require(
            limits["charges"][site - 1] == charge
            and limits["valences"][site - 1]
            == valence + (0 if directed else contact.GetBondTypeAsDouble()),
            f"{case}: charge or valence disagrees with SDF at XYZ {site}",
        )
        if symbol == "H":
            terminal = atom.GetDegree() == 1 and bond == _BT.SINGLE
            shared = atom.GetDegree() == 2 and directed and valence == 1
            require(
                charge == 0 and (terminal or shared) and site not in multiples,
                f"{case}: expected neutral terminal M–H or shared H donor at XYZ {site}",
            )
            counts["terminal_H_singles" if terminal else "shared_H_donors"] += 1
            continue
        expected = _MULTIPLE_DONORS.get(symbol, {}).get(valence)
        if symbol == "C" and (valence == 2 or bond == _BT.DOUBLE):
            require(
                bond == _BT.DOUBLE
                and valence == 2
                and charge == 0
                and atom.GetNumRadicalElectrons() == 0
                and site not in multiples,
                f"{case}: expected neutral M=C at XYZ {site}",
            )
            counts["metal_carbon_double"] += 1
            carbenes.append(site)
            continue
        if symbol == "B" and valence == 1 and bond == _BT.DOUBLE:
            require(charge == 0, f"{case}: charged borylene at XYZ {site}")
        if site in multiples:
            # A reviewed M=N=O retains the original M=N order in the audit
            # but its closed-shell ligand is written as neutral N and O+.
            nitrosyl = (
                symbol == "N"
                and valence == 3
                and charge == 0
                and atom.GetDegree() == 2
                and any(
                    other.GetSymbol() == "O"
                    and other.GetDegree() == 1
                    and other.GetFormalCharge() == 1
                    and (center, site, other.GetIdx() + 1) in nitrosyls
                    and target.GetBondBetweenAtoms(
                        atom.GetIdx(), other.GetIdx()
                    ).GetBondType()
                    == _BT.TRIPLE
                    for other in atom.GetNeighbors()
                )
            )
            require(
                directed and (expected == charge or nitrosyl),
                f"{case}: invalid multiple-bond donor {symbol}{site} at metal {center}",
            )
            if "assignment" in row:
                counts["assigned_" + _CONVERSION[multiples[site]]] += 1
        elif bond in (_BT.DOUBLE, _BT.TRIPLE):
            require(
                expected is None,
                f"{case}: unconverted metal multiple bond at XYZ {site}-{center}",
            )
            continue
        else:
            allowed = _SINGLE_DONORS.get(symbol, {}).get(valence, ())
            if not directed and not allowed:
                continue
            require(
                directed and charge in allowed,
                f"{case}: invalid {symbol}{site} donor state at metal {center}",
            )
        sign = "anionic" if charge < 0 else "neutral" if charge == 0 else "cationic"
        counts[f"{sign}_{symbol}_donors"] += 1
    require(
        multiples.keys() <= donors,
        f"{case}: metal_multiples contains a site without a donor-to-metal bond",
    )
    carbenes.sort()
    paired_field = json.dumps(carbenes, separators=(",", ":"))
    require(
        limits.get("paired_carbenes", []) == carbenes
        and bool(target.HasProp("PAIRED_CARBENES")) == bool(carbenes)
        and (
            not carbenes
            or (
                row["multiplicity"] == 1
                and target.GetProp("PAIRED_CARBENES") == paired_field
            )
        ),
        f"{case}: inconsistent paired carbene sites",
    )
    return multiples


def check_ligands(case: str, target: Chem.Mol) -> None:
    """Reject hidden hydrogens, open-shell ligands and implicit charge repairs."""
    # The input XYZ supplies all H atoms. Test the literal ligand valences
    # before RDKit cleanup can rewrite a single bond as a dative bond.
    mol = Chem.Mol(target)
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
    mol.UpdatePropertyCache(strict=False)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in _METALS:
            require(
                not atom.HasValenceViolation(),
                f"{case}: invalid explicit ligand valence at XYZ {atom.GetIdx() + 1}",
            )
    require(
        not Chem.SanitizeMol(mol, catchErrors=True),
        f"{case}: assigned SDF failed sanitization",
    )
    require(
        all(
            not a.GetNumExplicitHs()
            and (a.GetAtomicNum() in _METALS or not a.GetNumRadicalElectrons())
            and a.GetFormalCharge()
            == target.GetAtomWithIdx(a.GetIdx()).GetFormalCharge()
            for a in mol.GetAtoms()
        ),
        f"{case}: hidden hydrogen, nonmetal radical or charge changed by sanitization",
    )


def check_pyridine_oxides(row, source, target, counts):
    """Check the raw aromatic N–O motif independently of the integer fit."""
    mapping = row["constraints"]["source_to_xyz"]
    metal = row["constraints"]["metal"]
    for oxygen, nitrogen, *_ring in source.GetSubstructMatches(_PYRIDINE_OXIDE):
        o, n = mapping[oxygen], mapping[nitrogen]
        atom = target.GetAtomWithIdx(o - 1)
        if {a.GetIdx() + 1 for a in atom.GetNeighbors()} not in ({n}, {n, metal}):
            continue
        require(
            atom.GetFormalCharge() == -1
            and target.GetAtomWithIdx(n - 1).GetFormalCharge() == 1
            and target.GetBondBetweenAtoms(o - 1, n - 1).GetBondType() == _BT.SINGLE,
            f"{row['id']}: expected pyridine N{n}⁺–O{o}⁻",
        )
        counts["pyridine_N_oxide"] += 1


def check_assignment(
    row: dict,
    symbols: list[str],
    source: Chem.Mol | None,
    target: Chem.Mol,
    counts: Counter[str],
    multiples: dict[int, int],
) -> None:
    """Recompute all declared source differences from the unsanitized SDF."""
    case = row["id"]
    info = row["assignment"]
    constraints = row["constraints"]
    positions = constraints["source_to_xyz"]
    require(
        isinstance(info.get("reason"), str)
        and bool(info["reason"])
        and isinstance(info.get("detail"), dict),
        f"{case}: missing assignment reason or detail",
    )
    original = {}
    source_charges = [0] * len(symbols)
    if source is None:
        require(
            info["mapping"] == "none"
            and positions == []
            and row["graph_source"] == "XYZ + g-xTB WBO",
            f"{case}: inconsistent assignment without a source",
        )
    else:
        require(
            info["mapping"] in ("standard", "relaxed")
            and row["graph_source"] == "CSD smiles_csd_api",
            f"{case}: inconsistent assignment with a source",
        )
        check_positions(case, source, positions, symbols)
        for a in source.GetAtoms():
            source_charges[positions[a.GetIdx()] - 1] = a.GetFormalCharge()
        for b in source.GetBonds():
            i, j = sorted(
                (positions[b.GetBeginAtomIdx()], positions[b.GetEndAtomIdx()])
            )
            original[i, j] = b.GetBondTypeAsDouble()
    charges = [
        [i, source_charges[i - 1], a.GetFormalCharge()]
        for i, a in enumerate(target.GetAtoms(), 1)
        if source_charges[i - 1] != a.GetFormalCharge()
    ]
    orders: dict[tuple[int, int], int] = {}
    donors = []
    hydrogen = []
    added: Counter[int] = Counter()
    mapped = set(positions)
    for b in target.GetBonds():
        i, j = b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1
        if b.GetBondType() == _BT.DATIVE:
            require(
                b.GetBeginAtom().GetAtomicNum() not in _METALS
                and b.GetEndAtom().GetAtomicNum() in _METALS
                and j == constraints["metal"],
                f"{case}: invalid donor direction at XYZ {i} -> {j}",
            )
            donors.append(i)
            order = 9
        else:
            require(
                b.GetBondType() in (_BT.SINGLE, _BT.DOUBLE, _BT.TRIPLE),
                f"{case}: noninteger bond at XYZ {i}-{j}",
            )
            order = int(b.GetBondTypeAsDouble())
            for h, parent in ((i, j), (j, i)):
                if symbols[h - 1] == "H":
                    require(
                        order == 1
                        and target.GetAtomWithIdx(h - 1).GetFormalCharge() == 0,
                        f"{case}: expected a neutral singly bonded hydrogen at XYZ {h}",
                    )
                    hydrogen.append([h, parent])
                    if h not in mapped:
                        added[parent] += 1
        orders[min(i, j), max(i, j)] = order
    require(
        sorted(h for h, _ in hydrogen)
        == [i for i, s in enumerate(symbols, 1) if s == "H"],
        f"{case}: each XYZ H must have one covalent parent",
    )
    require(
        sorted(donors) == constraints["donors"] == info["donors"]
        and all(type(i) is int for i in constraints["donors"]),
        f"{case}: assigned donors disagree with SDF",
    )
    bracket_h = []
    if source is not None:
        for atom in source.GetAtoms():
            i = positions[atom.GetIdx()]
            n = atom.GetNumExplicitHs()
            if n and n != added[i]:
                bracket_h.append([i, n, added[i]])
    edits = []
    for i, j in sorted(original.keys() | orders.keys()):
        before = original.get((i, j), 0)
        after = orders.get((i, j), 0)
        site = j if i == constraints["metal"] else i
        if (
            before == after
            or (before == 1.5 and after in (1, 2))
            or (after == 9 and multiples.get(site, 1) == before)
        ):
            continue
        if source is not None and (i not in mapped or j not in mapped):
            # Unmapped H atoms are listed separately by parent and donor.
            continue
        edits.append([i, j, before, after])
    cohort = row["wbo_analysis"]["cohort"]
    run = next((r for r in row["gxtb"] if r["cohort"] == cohort), None)
    require(
        run is not None or (not row["gxtb"] and cohort is None),
        f"{case}: unknown WBO cohort",
    )
    measured = (
        {(min(i, j), max(i, j)) for i, j, _ in run["wbo_pairs"]} if run else set()
    )
    expected = {
        "charges": charges,
        "edits": edits,
        "hydrogens": sorted(hydrogen),
        "bracket_h": sorted(bracket_h),
        "unmeasured": [list(e) for e in sorted(orders.keys() - measured)],
    }
    for key, items in expected.items():
        require(
            info.get(key) == items,
            f"{case}: assigned {key} disagree with mapped source and SDF",
        )
        counts["assigned_" + key] += len(items)
    formula = (row.get("csd_input") or {}).get("formula")
    conflict = (
        source is not None and bool(formula) and not formula_matches(row, symbols)
    )
    require(
        info.get("formula_conflict") is conflict,
        f"{case}: incorrect CSD formula conflict",
    )
    counts["assigned_formula_conflicts"] += int(conflict)
    counts["assigned_" + info["mapping"]] += 1
    counts["assigned"] += 1
    counts["retained"] += 1
    counts["SDF_atoms"] += target.GetNumAtoms()


def audit_graph(
    row: dict, symbols: list[str], raw: str, target: Chem.Mol, counts: Counter[str]
) -> None:
    case = row["id"]
    params = Chem.SmilesParserParams()
    params.sanitize = False  # type: ignore[assignment]
    params.removeHs = False  # type: ignore[assignment]
    available = raw not in ("", "API_smiles_missing", "not_in_database")
    source = Chem.MolFromSmiles(raw, params) if available else None
    if available and source is None:
        raise ValueError(f"{case}: unreadable CSD API SMILES")
    require(
        Chem.GetFormalCharge(target) == row["charge"],
        f"{case}: molecular net charge changed",
    )
    require(
        [a.GetSymbol() for a in target.GetAtoms()] == symbols,
        f"{case}: SDF and XYZ atom inventories or order differ",
    )
    multiples = check_coordination(row, target, counts)
    check_ligands(case, target)
    if source is not None and "O" in symbols and "n" in raw:
        check_pyridine_oxides(row, source, target, counts)
    if "assignment" in row:
        check_assignment(row, symbols, source, target, counts, multiples)
        return
    if source is None:
        raise ValueError(f"{case}: missing CSD SMILES")
    require(
        Chem.GetFormalCharge(source) == row["charge"], f"{case}: CSD charge changed"
    )
    require(
        formula_matches(row, symbols), f"{case}: CSD formula or charge differs from XYZ"
    )
    constraints = row["constraints"]
    positions = constraints.get("source_to_xyz")
    check_positions(case, source, positions, symbols)
    raw_sites = set(positions)
    attached: Counter[int] = Counter()
    donors = []
    for i, symbol in enumerate(symbols, 1):
        if i in raw_sites:
            continue
        atom = target.GetAtomWithIdx(i - 1)
        require(
            symbol == "H" and atom.GetDegree() == 1,
            f"{case}: extra non-terminal H or unmapped heavy atom at XYZ {i}",
        )
        bond = atom.GetBonds()[0]
        parent = bond.GetOtherAtomIdx(i - 1) + 1
        # Bracket hydrogens, including those on the metal, have one single bond.
        require(
            parent in raw_sites
            and symbols[parent - 1] != "H"
            and bond.GetBondType() == _BT.SINGLE
            and atom.GetFormalCharge() == 0,
            f"{case}: unexpected additional H edge at XYZ {i}",
        )
        attached[parent] += 1
    for atom in source.GetAtoms():
        i = positions[atom.GetIdx()]
        if atom.GetAtomicNum() == 1:
            hydrogen = target.GetAtomWithIdx(i - 1)
            if target.GetBondBetweenAtoms(i - 1, constraints["metal"] - 1) is None:
                require(
                    hydrogen.GetDegree() == 1
                    and hydrogen.GetBonds()[0].GetBondType() == _BT.SINGLE
                    and hydrogen.GetFormalCharge() == 0,
                    f"{case}: expected one neutral covalent H at XYZ {i}",
                )
            counts["mapped_explicit_H"] += 1
        # Bracket H counts are specified by the source. An implicit H inferred
        # by a valence model does not establish its location in the input.
        n = atom.GetNumExplicitHs()
        if n or atom.GetNoImplicit():
            require(
                attached[i] == n,
                f"{case}: expected {n} bracket H at XYZ {i}, got {attached[i]}",
            )
            counts["bracket_H"] += n

    aromatic = []
    converted = {}
    for bond in source.GetBonds():
        a = positions[bond.GetBeginAtomIdx()]
        b = positions[bond.GetEndAtomIdx()]
        i, j = sorted((a, b))
        found = target.GetBondBetweenAtoms(i - 1, j - 1)
        if found is None:
            raise ValueError(f"{case}: missing CSD bond at XYZ {i}-{j}")
        before, after = bond.GetBondType(), found.GetBondType()
        if before in (_BT.SINGLE, _BT.DOUBLE, _BT.TRIPLE) and after == _BT.DATIVE:
            donor = found.GetBeginAtomIdx() + 1
            acceptor = found.GetEndAtomIdx() + 1
            require(
                found.GetBeginAtom().GetAtomicNum() not in _METALS
                and found.GetEndAtom().GetAtomicNum() in _METALS
                and acceptor == constraints["metal"],
                f"{case}: expected donor to metal, got XYZ {donor} -> {acceptor}",
            )
            donors.append(donor)
            order = int(bond.GetBondTypeAsDouble())
            if order > 1:
                converted[donor] = order
            counts[_CONVERSION[order]] += 1
        elif before == _BT.AROMATIC:
            aromatic.append([i, j])
            require(
                after in (_BT.SINGLE, _BT.DOUBLE),
                f"{case}: aromatic bond {i}-{j} resolved as {after}",
            )
            counts["aromatic_resolved"] += 1
        else:
            require(
                before == after, f"{case}: XYZ {i}-{j} changed from {before} to {after}"
            )
            if before == _BT.DATIVE:
                require(
                    found.GetBeginAtomIdx() + 1 == a,
                    f"{case}: reversed dative bond {i}-{j}",
                )
                donors.append(a)
            counts["fixed_edges"] += 1
            if (
                bond.GetBeginAtom().GetAtomicNum() in _METALS
                or bond.GetEndAtom().GetAtomicNum() in _METALS
            ):
                counts[
                    {_BT.SINGLE: "M-", _BT.DOUBLE: "M=", _BT.TRIPLE: "M#"}.get(
                        before, f"metal_{before}"
                    )
                ] += 1
    declared = constraints.get("donors")
    require(
        converted == multiples,
        f"{case}: metal_multiples differ from mapped CSD orders",
    )
    require(
        declared == sorted(donors) and all(type(i) is int for i in declared),
        f"{case}: declared donors {declared} differ from SDF donors {sorted(donors)}",
    )
    unresolved = constraints.get("unresolved")
    require(
        unresolved == sorted(aromatic)
        and all(type(value) is int for edge in unresolved for value in edge),
        f"{case}: unresolved pairs differ from raw aromatic edges",
    )
    # Every source edge was found. Each additional H accounts for exactly one
    # separate edge, so no further heavy or explicit-H edge can be present.
    require(
        target.GetNumBonds() == source.GetNumBonds() + sum(attached.values()),
        f"{case}: extra SDF edges",
    )
    counts["retained"] += 1
    counts["strict"] += 1
    counts["raw_edges"] += source.GetNumBonds()
    counts["SDF_atoms"] += target.GetNumAtoms()


def audit(root: Path, csd_csv: Path) -> Counter[str]:
    manifest = json.loads((root / "manifest.json").read_bytes())
    sources = load_sources(csd_csv, manifest["csd_sha256"])
    counts: Counter[str] = Counter(
        {
            "M-": 0,
            "M=": 0,
            "M#": 0,
            "single_to_dative": 0,
            "double_to_dative": 0,
            "triple_to_dative": 0,
            "assigned_double_to_dative": 0,
            "assigned_triple_to_dative": 0,
            "terminal_H_singles": 0,
            "shared_H_donors": 0,
            "mapped_explicit_H": 0,
            "bracket_H": 0,
            "aromatic_resolved": 0,
        }
    )
    seen: set[str] = set()
    for part in manifest["parts"]:
        before = counts["retained"]
        with (
            (root / part["metadata"]).open(encoding="utf-8") as metadata,
            (root / part["xyz"]).open(encoding="utf-8") as xyz,
            (root / part["sdf"]).open("rb") as sdf,
        ):
            molecules = iter(
                Chem.ForwardSDMolSupplier(
                    sdf, sanitize=False, removeHs=False, strictParsing=True
                )
            )
            for row in map(json.loads, metadata):
                case = row["id"]
                require(case not in seen, f"{case}: duplicate metadata ID")
                seen.add(case)
                symbols = xyz_symbols(row, xyz)
                raw, ref = sources.get(case, ("", None))
                require(
                    row["csd_input"] == ref,
                    f"{case}: CSD input row, hash or formula mismatch",
                )
                if row["status"] != "retained":
                    continue
                target = next(molecules, None)
                if (
                    target is None
                    or target.GetProp("_Name") != case
                    or target.GetProp("CASE_ID") != case
                ):
                    raise ValueError(
                        f"{case}: missing, invalid or misordered SDF record"
                    )
                audit_graph(row, symbols, raw, target, counts)
            require(not xyz.read().strip(), f"{part['xyz']}: surplus XYZ input")
            require(
                not any(True for _ in molecules), f"{part['sdf']}: surplus SDF record"
            )
        require(
            counts["retained"] - before == part["targets"],
            f"{part['sdf']}: target count",
        )
    require(
        counts["retained"] == manifest["targets"] and len(seen) == manifest["inputs"],
        "Manifest totals differ",
    )
    counts["inputs"] = len(seen)
    return counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--csd-csv", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.root, args.csd_csv), sort_keys=True))


if __name__ == "__main__":
    main()
