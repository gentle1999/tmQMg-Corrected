"""Verify direct and inferred records, graph constraints and aromatic WBO assignments."""

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter
from contextlib import ExitStack, nullcontext
from pathlib import Path
from zipfile import ZipFile

from dataset import CSD_SHA256, ROOT, TM
from raw import (
    LOG_INDEX,
    check_log_runs,
    check_run,
    check_xyz,
    file_digest,
    log_archives,
    read_log_index,
    require,
)
from wbo import GRAPH_SOURCE, assign

INDEX_FIELDS = {
    "excluded": ("id", "reason", "detail", "xyz", "metadata"),
    "inferred": ("id", "reason", "graph_source", "assignment", "xyz", "metadata"),
}
INDEX = {
    "excluded": "evidence/tables/excluded-records.csv",
    "inferred": "evidence/tables/inferred-assignments.csv",
}
SUPPLEMENTAL = "evidence/gxtb/supplemental.zip"
XYZ_SOURCE = "XYZ + g-xTB WBO"
MISSING_CSD = {
    hashlib.sha256(label.encode()).hexdigest()
    for label in ("", "API_smiles_missing", "not_in_database")
}
ELEMENTS = (  # noqa: SIM905
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La "
    "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi "
    "Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt "
    "Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
NUMBERS = {symbol.encode(): i for i, symbol in enumerate(ELEMENTS, 1)}
COMMON = {
    "id",
    "charge",
    "multiplicity",
    "original_smiles",
    "xyz_sha256",
    "gxtb",
    "csd_input",
    "benchmark",
    "status",
}
GRAPH = {
    "graph_sha256",
    "graph_source",
    "constraints",
    "wbo_analysis",
    "wbo_optimization",
}


def check_files(root, manifest):
    require(manifest["layout_version"] == 9, "Unexpected dataset layout")
    require(manifest["csd_sha256"] == CSD_SHA256, "Unexpected CSD source digest")
    names = {SUPPLEMENTAL, LOG_INDEX, *log_archives(manifest["parts"])}
    for i, part in enumerate(manifest["parts"], 1):
        for key, ext in (("xyz", "xyz"), ("metadata", "jsonl"), ("sdf", "sdf")):
            directory = "data" if key == "sdf" else "evidence/inputs"
            name = f"{directory}/tmqmg-corrected-{i:02}.{ext}"
            require(part[key] == name, f"Expected {name}")
            names.add(name)
    actual = {
        p.relative_to(root).as_posix()
        for directory in ("data", "evidence/inputs", "evidence/gxtb")
        for p in (root / directory).iterdir()
    }
    require(names == actual, "Data, input or g-xTB files differ from the part list")
    names.update(INDEX.values())
    require(
        not (root / "evidence/tables/pending-records.csv").exists(),
        "Obsolete pending index",
    )
    require(names == manifest["sha256"].keys(), "Incomplete or surplus file digests")
    for name in sorted(names):
        require(
            file_digest(root / name) == manifest["sha256"][name], f"{name}: SHA-256"
        )


def read_upstream(path):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for entry in csv.DictReader(stream):
            case = entry["id"]
            require(case not in rows, f"{case}: duplicate upstream record")
            rows[case] = (
                entry["smiles"],
                int(entry["charge"]),
                int(entry["n_atoms"]),
                int(entry["n_electrons"]),
                entry["metal_center"],
            )
    return rows


def check_csd(path, references):
    """Check each matched record and confirm the absence of the unmatched IDs."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for number, source in enumerate(csv.DictReader(stream), 2):
            case = source["IDs"]
            if case not in references:
                continue
            expected = {
                "row": number,
                "field": "smiles_csd_api",
                "sha256": hashlib.sha256(source["smiles_csd_api"].encode()).hexdigest(),
                "formula": source["formula_heaviest_fragment"],
            }
            require(references.pop(case) == expected, f"{case}: CSD input mismatch")
    require(all(ref is None for ref in references.values()), "Absent CSD references")


def check_supplemental(path, records):
    """Match each additional single point to its log, raw WBO and input geometry."""
    with ZipFile(path) as archive:
        expected = {"index.csv", "runs.json"}
        for case in records:
            expected.update((f"logs/supplemental/{case}.log", f"wbo/{case}.wbo"))
        names = archive.namelist()
        require(
            len(names) == len(expected) and set(names) == expected,
            "Missing, duplicate or unexpected supplemental ZIP members",
        )
        runs = json.loads(archive.read("runs.json"))
        rows = list(csv.DictReader(archive.read("index.csv").decode().splitlines()))
        index = {r["id"]: r for r in rows}
        require(
            len(index) == len(rows) and index.keys() == runs.keys() == records.keys(),
            "Supplemental index, run list and metadata IDs differ",
        )
        for case, (xyz_sha256, run) in records.items():
            entry = index[case]
            log_name = f"logs/supplemental/{case}.log"
            require(
                run == runs[case]
                and entry["cohort"] == run["cohort"] == "supplemental"
                and entry["xyz_sha256"] == xyz_sha256
                and entry["wbo_sha256"] == run["wbo_sha256"]
                and entry["log_path"] == log_name,
                f"{case}: supplemental index or calculation differs from metadata",
            )
            wbo = archive.read(f"wbo/{case}.wbo")
            require(
                hashlib.sha256(wbo).hexdigest() == run["wbo_sha256"]
                and [
                    [int(i), int(j), float(v)]
                    for i, j, v in map(bytes.split, wbo.splitlines())
                ]
                == run["wbo_pairs"],
                f"{case}: supplemental WBO file differs from calculation",
            )
            log = archive.read(log_name)
            command = re.search(rb"program call\s+:\s+(.+)", log)
            energy = re.search(rb"\| TOTAL ENERGY\s+([-\d.]+) Eh", log)
            gap = re.search(rb":: HOMO-LUMO gap\s+([-\d.]+) eV", log)
            require(
                hashlib.sha256(log).hexdigest() == entry["log_sha256"]
                and b"normal termination of xtb" in log
                and command
                and command[1].endswith(f" {case}.xyz {run['options']}".encode())
                and run["options"].startswith(
                    f"--gxtb --chrg {run['charge']} --uhf {run['uhf']} --wbo --sp "
                )
                and energy
                and float(energy[1]) == run["total_energy_Eh"]
                and gap
                and float(gap[1]) == run["homo_lumo_gap_eV"],
                f"{case}: supplemental log differs from calculation",
            )


def check_hydrogen_inventory(row, atoms):
    """Independently check H deficits against the same-ID fragment formula."""
    ref = row["csd_input"]
    formula = ((ref or {}).get("formula") or "").strip()
    match = re.fullmatch(r"((?:[A-Z][a-z]?\d+ *)+)(?:(\d*)([+-]))?", formula)
    missing = 0
    observed = Counter(line.split()[0].decode() for line in atoms)
    xyz_h = observed.pop("H", 0)
    if match:
        expected = Counter(
            {s: int(n) for s, n in re.findall(r"([A-Z][a-z]?)(\d+)", match[1])}
        )
        charge = int(match[3] + (match[2] or "1")) if match[3] else 0
        formula_h = expected.pop("H", 0)
        if charge == row["charge"] and expected == observed:
            missing = max(0, formula_h - xyz_h)
    detail = row.get("detail", {})
    require(
        (row.get("reason") == "missing_input_hydrogen") == bool(missing)
        and (
            not missing
            or (
                row["status"] == "excluded"
                and detail.get("formula_heaviest_fragment") == formula
                and detail.get("xyz_h") == xyz_h
                and detail.get("missing_h") == missing
            )
        ),
        f"{row['id']}: incorrect missing-H classification or counts",
    )


def check_inputs(row, atoms, source_rows):
    case = row["id"]
    status = row["status"]
    require(status in ("retained", "excluded"), f"{case}: invalid status")
    require(row["benchmark"] is (status == "retained"), f"{case}: benchmark mismatch")
    fields = COMMON | (GRAPH if row["benchmark"] else {"reason", "detail"})
    if row["benchmark"] and "assignment" in row:
        require(
            isinstance(row["assignment"], dict), f"{case}: invalid inferred assignment"
        )
        fields.add("assignment")
    require(
        row.keys() - {"primary_spin"} == fields, f"{case}: unexpected metadata fields"
    )
    numbers = [NUMBERS[line.split()[0]] for line in atoms]
    metals = [i for i, number in enumerate(numbers, 1) if number in TM]
    require(len(metals) == 1, f"{case}: expected one metal")
    metal = metals[0]
    if source_rows is not None:
        expected = (
            row["original_smiles"] or "",
            row["charge"],
            len(atoms),
            sum(numbers) - row["charge"],
            ELEMENTS[numbers[metal - 1] - 1],
        )
        require(
            source_rows.pop(case, None) == expected, f"{case}: upstream CSV mismatch"
        )
    ref = row["csd_input"]
    if ref is not None:
        require(
            ref.keys() == {"row", "field", "sha256", "formula"}
            and ref["row"] >= 2
            and ref["field"] == "smiles_csd_api"
            and re.fullmatch("[0-9a-f]{64}", ref["sha256"]),
            f"{case}: malformed CSD input",
        )
    check_hydrogen_inventory(row, atoms)
    cohorts = set()
    for run in row["gxtb"]:
        check_run(row, run)
        require(run["cohort"] not in cohorts, f"{case}: duplicate calculation cohort")
        cohorts.add(run["cohort"])
        pairs = set()
        for i, j, w in run["wbo_pairs"]:
            edge = min(i, j), max(i, j)
            require(
                1 <= edge[0] < edge[1] <= len(atoms)
                and edge not in pairs
                and math.isfinite(w),
                f"{case}: invalid WBO pair {i}-{j}",
            )
            pairs.add(edge)
    return metal


def read_graph(stream, row, run):
    """Hash the exact V3000 mol block and compare all SDF fields to the JSONL."""
    case = row["id"]
    block = []
    for line in stream:
        block.append(line)
        if line == b"M  END\n":
            break
    else:
        raise ValueError(f"{case}: incomplete or missing SDF")
    require(
        block[0].rstrip().decode() == case
        and block[3].endswith(b"V3000\n")
        and hashlib.sha256(b"".join(block)).hexdigest() == row["graph_sha256"],
        f"{case}: V3000 title, version or graph digest",
    )
    props = {}
    for line in stream:
        if line == b"$$$$\n":
            break
        match = re.fullmatch(rb"> +<([^>]+)>.*\n", line)
        if match is None:
            raise ValueError(f"{case}: malformed SDF property")
        key = match[1].decode()
        require(key not in props, f"{case}: duplicate SDF property {key}")
        props[key] = stream.readline().decode().rstrip("\n")
        require(
            stream.readline() == b"\n", f"{case}: expected SDF separator after {key}"
        )
    else:
        raise ValueError(f"{case}: unterminated SDF")
    expected = {
        "CASE_ID": case,
        "GRAPH_SOURCE": row["graph_source"],
        "WBO_SHA256": run["wbo_sha256"] if run else "",
        "INPUT_CHARGE": str(row["charge"]),
        "INPUT_MULTIPLICITY": str(row["multiplicity"]),
        "XYZ_SHA256": row["xyz_sha256"],
        "GRAPH_SHA256": row["graph_sha256"],
        "UPSTREAM_SMILES": row["original_smiles"] or "",
    }
    if "paired_carbenes" in row["constraints"]:
        expected["PAIRED_CARBENES"] = json.dumps(
            row["constraints"]["paired_carbenes"], separators=(",", ":")
        )
    if "assignment" in row:
        expected["INFERRED_ASSIGNMENT"] = json.dumps(
            row["assignment"], sort_keys=True, separators=(",", ":")
        )
    require(props == expected, f"{case}: SDF properties differ from metadata")
    return block


def check_nitrosyls(row, atoms, symbols, orders, charges, values, metal):
    """Recompute each declared terminal NO measurement from the raw inputs."""
    states = row.get("assignment", {}).get("detail", {}).get("ligand_states", [])
    result = set()
    for state in states:
        if state["kind"] != "nitrosyl":
            continue
        m, n, o = state["atoms"]
        x, y, z = (tuple(map(float, atoms[i - 1].split()[1:])) for i in (m, n, o))
        length = math.dist(y, z)
        cosine = sum((a - b) * (c - b) for a, b, c in zip(x, y, z, strict=True)) / (
            math.dist(x, y) * length
        )
        angle = math.degrees(math.acos(max(-1, min(1, cosine))))
        edge = min(n, o), max(n, o)
        wbo = values.get(edge, 0)
        require(
            m == metal
            and n not in result
            and symbols[n - 1] == b"N"
            and symbols[o - 1] == b"O"
            and charges[n - 1] == 0
            and charges[o - 1] == 1
            and orders.get(edge) == 3
            and orders.get((min(m, n), max(m, n))) == 9
            and sum(n in e or o in e for e in orders) == 2
            and angle >= 160
            and 1.1 < length < 1.24
            and 1.25 < wbo < 2.25
            and state["angle_deg"] == round(angle, 6)
            and state["no_angstrom"] == round(length, 7)
            and state["no_wbo"] == wbo,
            f"{row['id']}: invalid nitrosyl assignment at {n}-{o}",
        )
        result.add(n)
    return result


def check_graph(stream, row, atoms, metal):
    case = row["id"]
    require(
        type(row["multiplicity"]) is int and row["multiplicity"] == 1,
        f"{case}: expected a singlet input",
    )
    inferred = "assignment" in row
    ref = row["csd_input"]
    has_csd = ref is not None and ref["sha256"] not in MISSING_CSD
    run = min(
        row["gxtb"], key=lambda g: (g["cohort"] != "main", g["cohort"]), default=None
    )
    cohort = run["cohort"] if run else None
    require(
        (has_csd or (inferred and run is not None))
        and row["graph_source"] == (GRAPH_SOURCE if has_csd else XYZ_SOURCE)
        and row["wbo_analysis"] == {"cohort": cohort},
        f"{case}: incorrect source or WBO calculation",
    )
    values = {(min(i, j), max(i, j)): w for i, j, w in run["wbo_pairs"]} if run else {}
    block = read_graph(stream, row, run)
    n_atoms, n_bonds = map(int, block[5].split()[3:5])
    require(n_atoms == len(atoms), f"{case}: SDF atom count")
    atom_start = block.index(b"M  V30 BEGIN ATOM\n") + 1
    atom_end = block.index(b"M  V30 END ATOM\n", atom_start)
    charges = []
    symbols = []
    for index, (xyz, line) in enumerate(
        zip(atoms, block[atom_start:atom_end], strict=True), 1
    ):
        fields = line.split()
        symbol, *position = xyz.split()
        require(
            fields[:2] == [b"M", b"V30"]
            and int(fields[2]) == index
            and fields[3] == symbol
            and list(map(float, fields[4:7])) == list(map(float, position)),
            f"{case}: atom {index} differs from XYZ",
        )
        symbols.append(symbol)
        require(
            not any(v.startswith(b"RAD=") for v in fields[8:]),
            f"{case}: unexpected radical annotation at atom {index}",
        )
        charges.append(
            next((int(v[4:]) for v in fields[8:] if v.startswith(b"CHG=")), 0)
        )
    require(sum(charges) == row["charge"], f"{case}: incorrect total charge")
    bond_start = block.index(b"M  V30 BEGIN BOND\n", atom_end) + 1
    bond_end = block.index(b"M  V30 END BOND\n", bond_start)
    require(n_bonds == bond_end - bond_start, f"{case}: SDF bond count")
    constraints = row["constraints"]
    mapping = constraints["source_to_xyz"]
    mapped = set(mapping)
    require(
        isinstance(mapping, list)
        and bool(mapping) == has_csd
        and len(mapped) == len(mapping)
        and all(type(i) is int and 1 <= i <= n_atoms for i in mapped),
        f"{case}: invalid CSD-to-XYZ atom mapping",
    )
    donors = []
    orders = {}
    valences = [0] * n_atoms
    for index, line in enumerate(block[bond_start:bond_end], 1):
        fields = line.split()
        number, order, i, j = map(int, fields[2:6])
        edge = min(i, j), max(i, j)
        require(
            fields[:2] == [b"M", b"V30"]
            and number == index
            and 1 <= edge[0] < edge[1] <= n_atoms
            and order in (1, 2, 3, 9)
            and edge not in orders,
            f"{case}: invalid or duplicate bond {i}-{j}",
        )
        orders[edge] = order
        if order == 9:
            donor_ok = i in mapped or symbols[i - 1] == b"H"
            require(
                j == metal and (not has_csd or (j in mapped and donor_ok)),
                f"{case}: invalid donor-to-metal bond at {i}-{j}",
            )
            donors.append(i)
            continue
        valences[i - 1] += order
        valences[j - 1] += order
    nitrosyls = check_nitrosyls(row, atoms, symbols, orders, charges, values, metal)
    multiples = dict(constraints["metal_multiples"])
    require(
        all(
            type(i) is type(n) is int and i in donors and n in (2, 3)
            for i, n in multiples.items()
        ),
        f"{case}: invalid metal multiple-bond assignment",
    )
    carbenes = []
    for i, symbol in enumerate(symbols, 1):
        v, q = valences[i - 1], charges[i - 1]
        contact = orders.get((min(i, metal), max(i, metal)))
        if symbol == b"H":
            require(
                (v, q) == (1, 0) and contact in (None, 1, 9),
                f"{case}: H must be neutral with one single bond at {i}",
            )
        if i in multiples and i not in nitrosyls:
            octet = {
                b"B": 5,
                b"C": 4,
                b"Si": 4,
                b"N": 3,
                b"P": 3,
                b"As": 3,
                b"O": 2,
                b"S": 2,
                b"Se": 2,
            }
            require(
                symbol in octet
                and q == v - octet[symbol]
                and q < 0
                and (symbol != b"B" or v == 2),
                f"{case}: invalid ionic multiple-bond donor at {i}",
            )
        if contact is not None:
            detached = v - (0 if contact == 9 else contact)
            if symbol == b"B" and detached == 1:
                require(
                    contact == 2 and q == 0,
                    f"{case}: expected neutral M=B–R at {i}",
                )
            if (
                symbol in (b"Cl", b"F", b"Br", b"I")
                and detached == 0
                and (not has_csd or contact in (1, 9))
            ):
                require(contact == 9 and q == -1, f"{case}: invalid halide at {i}")
            if symbol == b"C" and (detached == 2 or contact == 2):
                require(
                    contact == 2 and detached == 2 and q == 0,
                    f"{case}: expected neutral M=C at {i}",
                )
                carbenes.append(i)
            elif symbol == b"C" and detached in (1, 3, 4):
                require(
                    contact == 9 and q == detached - 4,
                    f"{case}: invalid carbon donor at {i}",
                )
    paired = constraints.get("paired_carbenes", [])
    require(
        paired == carbenes and all(type(i) is int for i in paired),
        f"{case}: paired carbenes must list every M=C carbon exactly once",
    )
    unresolved = {(i, j) for i, j in constraints["unresolved"]}
    require(
        all(type(i) is int for i in constraints["donors"])
        and constraints
        == {
            "charges": charges,
            "valences": valences,
            "metal": metal,
            "donors": sorted(donors),
            "metal_multiples": [[i, multiples[i]] for i in sorted(multiples)],
            **({"paired_carbenes": carbenes} if carbenes else {}),
            "source_to_xyz": mapping,
            "unresolved": [list(e) for e in sorted(unresolved)],
        },
        f"{case}: graph differs from its constraints",
    )
    require(
        unresolved <= values.keys()
        and all(
            type(i) is type(j) is int
            and i < j
            and i in mapped
            and j in mapped
            and orders.get((i, j)) in (1, 2)
            for i, j in unresolved
        ),
        f"{case}: unresolved bond missing from SDF or WBO, or invalid aromatic order",
    )
    # Only fixed covalent bonds contribute to the valence to subtract here.
    remaining = valences.copy()
    for (i, j), order in orders.items():
        if order != 9 and (i, j) not in unresolved:
            remaining[i - 1] -= order
            remaining[j - 1] -= order
    fitted, report = assign(unresolved, remaining, values)
    require(
        fitted == {edge: orders[edge] for edge in unresolved},
        f"{case}: nonoptimal or noncanonical aromatic assignment",
    )
    require(report == row["wbo_optimization"], f"{case}: WBO objective differs")
    if inferred:
        check_assignment(row, symbols, orders, charges, values, has_csd)
    metal_orders = Counter(b for edge, b in orders.items() if metal in edge)
    return {
        "fixed": len(orders) - len(unresolved),
        "unresolved": len(unresolved),
        "metal_single": metal_orders[1],
        "metal_dative": metal_orders[9],
        "metal_double": metal_orders[2],
        "metal_triple": metal_orders[3],
    }


def check_assignment(row, symbols, orders, charges, values, has_csd):
    """Compare itemized inferences with the actual SDF and the chosen calculation."""
    case = row["id"]
    audit = row["assignment"]
    require(
        audit.get("reason")
        and isinstance(audit.get("detail"), dict)
        and audit.get("mapping") in (("standard", "relaxed") if has_csd else ("none",))
        and isinstance(audit.get("fit"), dict),
        f"{case}: invalid assignment reason, detail, mapping or fit",
    )
    edits = audit["edits"]
    measured = orders.keys() & values.keys()
    error = math.fsum(
        ((1 if orders[e] == 9 else orders[e]) - values[e]) ** 2 for e in measured
    )
    require(
        audit["fit"] == {"observed": len(measured), "squared_error": error}
        and audit["donors"] == row["constraints"]["donors"]
        and audit["aromatic"] == row["constraints"]["unresolved"],
        f"{case}: assigned contacts or WBO fit differ",
    )
    mapped = set(row["constraints"]["source_to_xyz"])
    metal = row["constraints"]["metal"]
    multiples = dict(row["constraints"]["metal_multiples"])
    previous = (0, 0)
    for i, j, before, after in edits:
        require(
            type(i) is type(j) is int
            and 1 <= i < j <= len(symbols)
            and previous < (i, j)
            and (not has_csd or (i in mapped and j in mapped))
            and before in (0, 1, 1.5, 2, 3)
            and before != after
            and after == orders.get((i, j), 0)
            and not (after == 9 and before == multiples.get(j if i == metal else i, 1))
            and not (before == 1.5 and after in (1, 2)),
            f"{case}: invalid bond edit at {i}-{j}",
        )
        previous = (i, j)
    changed = audit["charges"]
    last = 0
    for i, before, after in changed:
        require(
            type(i) is type(before) is type(after) is int
            and last < i <= len(symbols)
            and before != after
            and after == charges[i - 1],
            f"{case}: invalid charge change at {i}",
        )
        last = i
    if not has_csd:
        require(
            edits == [[i, j, 0, b] for (i, j), b in sorted(orders.items())]
            and changed == [[i, 0, q] for i, q in enumerate(charges, 1) if q],
            f"{case}: incomplete source-free assignment",
        )
    # Shared H keeps its covalent parent even when it also donates to the metal.
    hydrogens = sorted(
        [h, p]
        for (i, j), order in orders.items()
        for h, p in ((i, j), (j, i))
        if symbols[h - 1] == b"H" and order == 1
    )
    require(
        audit["hydrogens"] == hydrogens
        and [h for h, _ in hydrogens]
        == [i for i, s in enumerate(symbols, 1) if s == b"H"]
        and audit["unmeasured"]
        == [list(edge) for edge in sorted(orders.keys() - values.keys())],
        f"{case}: hydrogen or unmeasured bond inventory differs",
    )


def check_index(row, part, indexes, reasons):
    key = "inferred" if row["benchmark"] else "excluded"
    case = row["id"]
    if key == "inferred":
        payload = row["assignment"]
        reason = payload["reason"]
        fields = [row["graph_source"]]
    else:
        payload = row["detail"]
        reason = row["reason"]
        fields = []
    require(
        isinstance(reason, str) and reason and isinstance(payload, dict),
        f"{case}: missing {key} reason or detail",
    )
    detail = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    expected = [case, reason, *fields, detail, part["xyz"], part["metadata"]]
    require(next(indexes[key], None) == expected, f"{case}: {key} index mismatch")
    reasons[key][reason] += 1


def validate(root, manifest, source_rows=None, archive=None, csd_csv=None):
    check_files(root, manifest)
    logs = read_log_index(root / LOG_INDEX)
    statuses: Counter[str] = Counter()
    graph_sources: Counter[str] = Counter()
    reasons: dict[str, Counter[str]] = {status: Counter() for status in INDEX}
    references = {}
    spin = {}
    gxtb_cases = gxtb_runs = 0
    supplemental = {}
    bonds: Counter[str] = Counter()
    errors = []
    previous = ""
    with ExitStack() as stack:
        indexes = {}
        for status, name in INDEX.items():
            stream = stack.enter_context(
                (root / name).open(encoding="utf-8", newline="")
            )
            table = csv.reader(stream)
            require(tuple(next(table)) == INDEX_FIELDS[status], f"{name}: index fields")
            indexes[status] = table
        for part in manifest["parts"]:
            inputs = targets = 0
            with (
                (root / part["xyz"]).open("rb") as xyz,
                (root / part["metadata"]).open(encoding="utf-8") as metadata,
                (root / part["sdf"]).open("rb") as sdf,
            ):
                for row in map(json.loads, metadata):
                    case = row["id"]
                    require(case > previous, f"{case}: duplicate or unsorted ID")
                    if not inputs:
                        require(case == part["first"], f"{case}: unexpected first ID")
                    previous = case
                    inputs += 1
                    atoms = check_xyz(xyz, row, archive)
                    metal = check_inputs(row, atoms, source_rows)
                    check_log_runs(row, logs.pop(case, {}))
                    status = row["status"]
                    statuses[status] += 1
                    gxtb_cases += bool(row["gxtb"])
                    gxtb_runs += len(row["gxtb"])
                    for run in row["gxtb"]:
                        if run["cohort"] == "supplemental":
                            supplemental[case] = (row["xyz_sha256"], run)
                    if csd_csv is not None:
                        references[case] = row["csd_input"]
                    if "primary_spin" in row:
                        spin[case] = row["primary_spin"]
                    if row["benchmark"]:
                        bonds.update(check_graph(sdf, row, atoms, metal))
                        graph_sources[row["graph_source"]] += 1
                        targets += 1
                        if row["constraints"]["unresolved"]:
                            errors.append(row["wbo_optimization"]["squared_error"])
                    if not row["benchmark"] or "assignment" in row:
                        check_index(row, part, indexes, reasons)
                require(
                    not xyz.read(1) and not sdf.read(1),
                    f"{part['xyz']}: surplus XYZ or SDF",
                )
            require(
                inputs
                and (previous, inputs, targets)
                == (part["last"], part["inputs"], part["targets"]),
                f"{part['metadata']}: ID range or counts differ",
            )
        for status, table in indexes.items():
            require(next(table, None) is None, f"{status}: surplus index entries")
    require(not source_rows, "Unused upstream CSV records")
    require(not logs, "Unused original log index records")
    # Match the canonical JSON and final newline written by spin_inputs.py.
    spin_json = json.dumps(spin, sort_keys=True, separators=(",", ":")) + "\n"
    require(
        hashlib.sha256(spin_json.encode()).hexdigest() == manifest["spin_sha256"],
        "Primary spin observations differ from the source digest",
    )
    if csd_csv is not None:
        check_csd(csd_csv, references)
    supplemental_runs = len(supplemental)
    check_supplemental(root / SUPPLEMENTAL, supplemental)
    require(
        statuses.total() == manifest["inputs"]
        and statuses["retained"] == manifest["targets"]
        and dict(graph_sources) == manifest["graph_sources"]
        and manifest["pending"] == 0
        and manifest["pending_reasons"] == {}
        and reasons["inferred"].total() == manifest["inferred"]
        and dict(reasons["inferred"]) == manifest["inference_reasons"]
        and dict(reasons["excluded"]) == manifest["exclusions"],
        "Status counts differ from manifest",
    )
    require(
        (gxtb_cases, gxtb_runs, supplemental_runs)
        == (
            manifest["gxtb_cases"],
            manifest["gxtb_runs"],
            manifest["supplemental_runs"],
        ),
        "Archived calculation counts differ",
    )
    print(
        f"Verified {statuses.total():,} inputs, {statuses['retained']:,} retained "
        f"({statuses['retained'] - manifest['inferred']:,} direct and {manifest['inferred']:,} inferred) "
        f"and {statuses['excluded']:,} excluded."
    )
    print(
        f"Verified {bonds['fixed']:,} bonds outside aromatic assignment. SDF metal bonds include "
        f"{bonds['metal_single']:,} covalent singles, {bonds['metal_dative']:,} donor-to-metal bonds, "
        f"{bonds['metal_double']:,} doubles and {bonds['metal_triple']:,} triples."
    )
    print(
        f"Verified {gxtb_runs:,} raw WBO lists ({supplemental_runs:,} supplemental) "
        f"and {bonds['unresolved']:,} aromatic bond assignments "
        f"in {len(errors):,} graphs, squared error {math.fsum(errors):.6f}."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument(
        "--upstream-csv", type=Path, help="Original tmQMg properties and targets CSV"
    )
    parser.add_argument(
        "--upstream-xyz", type=Path, help="Original tmQMg XYZ ZIP archive"
    )
    parser.add_argument("--csd-csv", type=Path, help="Original CSD transcription CSV")
    args = parser.parse_args()
    manifest = json.loads((args.root / "manifest.json").read_bytes())
    for path, key in (
        (args.upstream_csv, "source_csv_sha256"),
        (args.upstream_xyz, "source_xyz_zip_sha256"),
        (args.csd_csv, "csd_sha256"),
    ):
        if path is not None:
            require(file_digest(path) == manifest[key], f"{path}: unexpected digest")
    rows = read_upstream(args.upstream_csv) if args.upstream_csv else None
    with ZipFile(args.upstream_xyz) if args.upstream_xyz else nullcontext() as archive:
        validate(args.root, manifest, rows, archive, args.csd_csv)


if __name__ == "__main__":
    main()
