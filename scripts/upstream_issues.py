"""Check upstream tmQMg labels directly against the inputs and selected Lewis graphs."""

import argparse
import csv
import json
import os
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

from rdkit import Chem

from dataset import ROOT, TM, explicit_h_parser
from ligand_edits import classify, heavy_skeleton

PARAMS = explicit_h_parser(sanitize=False)
ELEMENTS = Chem.GetPeriodicTable()


def xyz_records(stream):
    for count in stream:
        fields = dict(item.split("=", 1) for item in next(stream).split())
        atoms = Counter(next(stream).split()[0] for _ in range(int(count)))
        yield fields, atoms


def formula(atoms):
    return " ".join(f"{element}{n}" for element, n in sorted(atoms.items()) if n)


def electrons(composition, charge):
    return sum(ELEMENTS.GetAtomicNumber(s) * n for s, n in composition.items()) - charge


class MetalState(NamedTuple):
    formal_charge: int
    parent_h: int
    terminal_neutral_h: int
    terminal_hydride: int


def metal_state(atom):
    """Read the formal charge and the hydrogen counts as written."""
    charge = atom.GetFormalCharge()
    parent_h = atom.GetTotalNumHs(includeNeighbors=False)
    terminal = Counter(
        h.GetFormalCharge()
        for h in atom.GetNeighbors()
        if h.GetAtomicNum() == 1 and h.GetDegree() == 1
    )
    if terminal.keys() - {0, -1}:
        raise ValueError(f"Unsupported terminal H charge on {atom.GetSymbol()}")
    return MetalState(charge, parent_h, terminal[0], terminal[-1])


def audit_metal_pair(case, upstream, reference):
    """Record direct differences separately from the annotation checks."""
    centers = [
        [a for a in mol.GetAtoms() if a.GetAtomicNum() in TM]
        for mol in (upstream, reference)
    ]
    if any(len(atoms) != 1 for atoms in centers):
        return None
    (old,), (new,) = centers
    if old.GetSymbol() != new.GetSymbol():
        return None
    before, after = metal_state(old), metal_state(new)
    delta = after.formal_charge - before.formal_charge
    return (case, old.GetSymbol(), *before, *after, delta)


def label_constraints(mol, record, xyz_atoms):
    atoms = Counter(a.GetSymbol() for a in mol.GetAtoms())
    atoms["H"] += sum(a.GetTotalNumHs() for a in mol.GetAtoms())
    charge = Chem.GetFormalCharge(mol)
    input_charge = record["charge"]
    old_e = electrons(atoms, charge)
    xyz_e = electrons(xyz_atoms, input_charge)
    unpaired = record["multiplicity"] - 1
    state = []
    if charge != input_charge:
        state.append(f"charge {charge}/{input_charge}")
    if old_e != xyz_e:
        state.append(f"electrons {old_e}/{xyz_e}")
    if old_e < unpaired or (old_e - unpaired) % 2:
        state.append(f"electrons {old_e}, input multiplicity {unpaired + 1}")
    composition = (
        "" if +atoms == xyz_atoms else f"{formula(atoms)} / {formula(xyz_atoms)}"
    )
    return "; ".join(state), composition


def path_key(ranks, i, j, k):
    return (min(ranks[i], ranks[k]), ranks[j], max(ranks[i], ranks[k]))


def alternating_sites(mol, ranks):
    sites = set()
    for atom in mol.GetAtoms():
        opposite = [
            a.GetIdx()
            for a in atom.GetNeighbors()
            if a.GetFormalCharge() * atom.GetFormalCharge() < 0
        ]
        for i, k in combinations(opposite, 2):
            sites.add(path_key(ranks, i, atom.GetIdx(), k))
    return sites


DIENE = Chem.MolFromSmarts("[*]=[*]-[*]=[*]")
AROMATIC = Chem.MolFromSmarts("[a]:[a]:[a]")


def conjugated_sites(mol, ranks):
    sites = set()
    for query in (DIENE, AROMATIC):
        for match in mol.GetSubstructMatches(query, uniquify=False, maxMatches=0):
            for i, j, k in zip(match, match[1:], match[2:], strict=False):
                if all(mol.GetAtomWithIdx(a).GetFormalCharge() == 0 for a in (i, j, k)):
                    sites.add(path_key(ranks, i, j, k))
    return sites


@lru_cache(maxsize=4096)
def fragment(smiles):
    mol = Chem.MolFromSmiles(smiles, PARAMS)
    mol.UpdatePropertyCache(strict=False)
    return mol


def ranks(mol):
    graph, _ = heavy_skeleton(mol)
    return list(Chem.CanonicalRankAtoms(graph, breakTies=False))


def alternating_charge_hits(edit):
    alternation = []
    for group in edit["matched_skeletons"]:
        before, after = set(group["upstream_forms"]), set(group["sdf_forms"])
        # Discard ambiguous pairings between different copies of the same skeleton.
        if len(before) != 1 or len(after) != 1:
            continue
        left, right = before.pop(), after.pop()
        a, b = fragment(left), fragment(right)
        if Chem.GetFormalCharge(a) == Chem.GetFormalCharge(b) and sum(
            x.GetTotalNumHs() for x in a.GetAtoms()
        ) == sum(x.GetTotalNumHs() for x in b.GetAtoms()):
            continue
        if "+" in left and "-" in left:
            sites = alternating_sites(a, ranks(a))
            if sites:
                right_ranks = ranks(b)
                if (sites - alternating_sites(b, right_ranks)) & conjugated_sites(
                    b, right_ranks
                ):
                    alternation.append(group["skeleton"])
    return "|".join(alternation)


@lru_cache(maxsize=8192)
def charge_and_h(form):
    mol = Chem.MolFromSmiles(form, sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    return Chem.GetFormalCharge(mol), sum(a.GetTotalNumHs() for a in mol.GetAtoms())


@lru_cache(maxsize=8192)
def hydrogen_sites(form):
    """Canonical heavy-atom skeleton with the written H count on each site."""
    mol = fragment(form)
    graph, indices = heavy_skeleton(mol)
    for atom, idx in zip(graph.GetAtoms(), indices, strict=True):
        atom.SetNumExplicitHs(
            mol.GetAtomWithIdx(idx).GetTotalNumHs(includeNeighbors=True)
        )
    graph.UpdatePropertyCache(strict=False)
    return Chem.MolToSmiles(graph, allHsExplicit=True)


def add_ligand_issue_types(row, edit):
    connections = set()
    if edit["unmatched_skeletons"]:
        connections.add("heavy_atom_skeleton")
    bonds = set()
    for group in edit["matched_skeletons"]:
        kinds = {change["kind"] for change in group["changes"]}
        # Symmetry ranks can differ between atom orderings of the same graph.
        if (
            "attached_H" in kinds
            and not row["composition"]
            and Counter(map(hydrogen_sites, group["upstream_forms"]))
            != Counter(map(hydrogen_sites, group["sdf_forms"]))
        ):
            connections.add("hydrogen_site")
        if kinds & {"bond_order", "ring_order"}:
            old, new = (
                Counter(map(charge_and_h, group[k]))
                for k in ("upstream_forms", "sdf_forms")
            )
            if old != new:
                bonds.add(group["skeleton"])
    for key, hits in (
        ("connectivity", connections),
        ("bond_order", bonds),
    ):
        if hits:
            row[key] = "|".join(sorted(hits))


ISSUE_TYPES: tuple[str, ...] = (
    "electronic_state",
    "composition",
    "connectivity",
    "bond_order",
    "alternating_charges",
)
COVERAGE = (
    "retained",
    "pairs",
    "missing",
    "unreadable",
    "different_ligand_inventory",
    "flagged",
    "ligand_edits",
    "metal_pairs",
)


def analyze_part(part, root=ROOT):
    coverage: Counter[str] = Counter()
    issues, edits, metals = [], [], []
    with (
        (root / part["metadata"]).open() as meta,
        (root / part["xyz"]).open() as xyz,
        (root / part["sdf"]).open("rb") as sdf,
    ):
        references = iter(
            Chem.ForwardSDMolSupplier(sdf, sanitize=False, removeHs=False)
        )
        for line, (fields, atoms) in zip(meta, xyz_records(xyz), strict=True):
            record = json.loads(line)
            case = record["id"]
            if (case, record["charge"], record["multiplicity"]) != (
                fields["id"],
                int(fields["charge"]),
                int(fields["multiplicity"]),
            ):
                raise ValueError(f"Misaligned XYZ for {case}")
            if record["benchmark"] != (record["status"] == "retained"):
                raise ValueError(f"{case}: status and benchmark disagree")
            if not record["benchmark"]:
                continue
            coverage["retained"] += 1
            reference = next(references, None)
            if reference is None or reference.GetProp("CASE_ID") != case:
                raise ValueError(f"Missing or misaligned SDF for {case}")
            if not record["original_smiles"]:
                coverage["missing"] += 1
                continue
            upstream = Chem.MolFromSmiles(record["original_smiles"], PARAMS)
            if upstream is None:
                coverage["unreadable"] += 1
                continue
            coverage["pairs"] += 1
            upstream.UpdatePropertyCache(strict=False)
            # The retained SDF already contains every atom from XYZ.
            for atom in reference.GetAtoms():
                atom.SetNoImplicit(True)
            reference.UpdatePropertyCache(strict=False)
            state, composition = label_constraints(upstream, record, atoms)
            row = {"electronic_state": state, "composition": composition}
            metal = audit_metal_pair(case, upstream, reference)
            if metal is not None:
                metals.append(metal)
            edit = classify(upstream, reference)
            if edit is None:
                coverage["different_ligand_inventory"] += 1
            else:
                row["alternating_charges"] = alternating_charge_hits(edit)
                add_ligand_issue_types(row, edit)
                if (
                    row["alternating_charges"]
                    or row.get("connectivity")
                    or row.get("bond_order")
                ):
                    edits.append({"id": case, **edit})
            if any(row.values()):
                issues.append({"id": case, **row})
        if next(references, False) is not False:
            raise ValueError(f"Extra SDF record in {part['sdf']}")
    return coverage, issues, edits, metals


def write_issues(output, root=ROOT, jobs=8):
    manifest = json.loads((root / "manifest.json").read_bytes())
    coverage: Counter[str] = Counter()
    with (
        (output / "metal-valence-audit.csv").open("w", newline="") as audit,
        (output / "upstream-issue-types.csv").open("w", newline="") as types,
        (output / "ligand-edits.jsonl").open("w") as edits,
        ProcessPoolExecutor(max_workers=jobs) as pool,
    ):
        writer = csv.writer(audit, lineterminator="\n")
        type_writer = csv.DictWriter(types, ("id", *ISSUE_TYPES), lineterminator="\n")
        type_writer.writeheader()
        state_columns = [
            f"{side}_{field}"
            for side in ("upstream", "reference")
            for field in MetalState._fields
        ]
        writer.writerow(("id", "metal", *state_columns, "formal_charge_delta"))
        # Check every available pair. The ordered map preserves manifest order.
        analyze = partial(analyze_part, root=root)
        for counts, rows, details, metals in pool.map(analyze, manifest["parts"]):
            coverage.update(counts)
            coverage["flagged"] += len(rows)
            coverage["ligand_edits"] += len(details)
            coverage["metal_pairs"] += len(metals)
            type_writer.writerows(rows)
            writer.writerows(metals)
            for edit in details:
                print(
                    json.dumps(edit, ensure_ascii=False, separators=(",", ":")),
                    file=edits,
                )
    if coverage["retained"] != manifest["targets"]:
        raise ValueError("Retained count differs from the manifest")
    if coverage["retained"] != sum(
        coverage[k] for k in ("pairs", "missing", "unreadable")
    ):
        raise ValueError("Comparison counts do not partition the retained IDs")
    with (output / "upstream-coverage.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("metric", "count"))
        writer.writerows((key, coverage[key]) for key in COVERAGE)
    print({k: coverage[k] for k in COVERAGE})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    tables = args.root / "evidence/tables"
    tables.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=tables) as directory:
        output = Path(directory)
        write_issues(output, args.root, args.jobs)
        for table in output.iterdir():
            table.replace(tables / table.name)


if __name__ == "__main__":
    main()
