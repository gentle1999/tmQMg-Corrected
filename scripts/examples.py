"""Compare upstream and reference annotations in 3D case studies and compact 2D examples."""

import argparse
import csv
import json
import math
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from itertools import islice
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from case_studies import CASES, render_cases
from dataset import ROOT, TM, explicit_h_parser
from ligand_edits import heavy_skeleton
from upstream_issues import electrons, formula

LABELS = {
    "bond_order": "Intraligand bond order",
    "connectivity": "Ligand or counterion connectivity",
    "electronic_state": "Charge or electron count",
    "composition": "Atomic composition",
    "alternating_charges": "Alternating charges in a conjugated system",
}
SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)


def read_issues(root):
    issues = {}
    with (root / "evidence/tables/upstream-issue-types.csv").open() as stream:
        rows = csv.DictReader(stream)
        if set(rows.fieldnames or ()) != {"id", *LABELS}:
            raise ValueError("Unexpected issue categories")
        for row in rows:
            case = row["id"]
            labels = {key: row[key] for key in LABELS if row[key]}
            if not labels or case in issues:
                raise ValueError(f"{case}: empty or duplicated issue record")
            issues[case] = labels
    return issues


def candidates(root, manifest, issues):
    """Rank compact examples, preferring those with a single annotated difference."""
    retained = set()
    studies = {}
    choices: dict[str, list[tuple]] = defaultdict(list)
    for part in manifest["parts"]:
        with (
            (root / part["metadata"]).open() as meta,
            (root / part["xyz"]).open() as xyz,
        ):
            for line in meta:
                row = json.loads(line)
                case = row["id"]
                n = int(next(xyz))
                if next(xyz).split()[0] != f"id={case}":
                    raise ValueError(f"{case}: XYZ and metadata out of order")
                coords = list(islice(xyz, n))
                if row["benchmark"] != (row["status"] == "retained"):
                    raise ValueError(f"{case}: status and benchmark disagree")
                if not row["benchmark"]:
                    continue
                if case in retained:
                    raise ValueError(f"{case}: duplicated retained ID")
                retained.add(case)
                if case not in issues:
                    continue
                if case in CASES:
                    studies[case] = (row, coords)
                    continue
                for key in issues[case]:
                    group = choices[key]
                    group.append((len(issues[case]), n, case, row, coords))
                    group.sort(key=lambda item: item[:3])
                    if len(group) > 12:
                        group.pop()
    if len(retained) != manifest["targets"] or issues.keys() - retained:
        raise ValueError("Issue table or manifest disagrees with the retained IDs")

    shortlist = {key: [item[2] for item in items] for key, items in choices.items()}
    records = {
        case: (row, coords)
        for items in choices.values()
        for _, _, case, row, coords in items
    }
    records.update(studies)
    wanted = set(records)
    selected = {}
    for part in manifest["parts"]:
        if not wanted:
            break
        with (root / part["sdf"]).open("rb") as stream:
            for mol in Chem.ForwardSDMolSupplier(
                stream, sanitize=False, removeHs=False
            ):
                if mol is None:
                    raise ValueError(f"Unreadable SDF in {part['sdf']}")
                case = mol.GetProp("CASE_ID")
                if case in wanted:
                    selected[case] = (*records[case], mol)
                    wanted.remove(case)
    if wanted:
        raise ValueError(f"Missing retained SDF for {sorted(wanted)}")
    return shortlist, selected


def drawing_copy(mol):
    """Keep hydrogens on the parent labels and preserve charged hydrides."""
    mol.UpdatePropertyCache(strict=False)
    params = Chem.RemoveHsParameters()
    params.updateExplicitCount = True  # type: ignore[assignment]
    params.removeHydrides = False  # type: ignore[assignment]
    copy = Chem.RemoveHs(mol, params, sanitize=False)
    copy.UpdatePropertyCache(strict=False)
    Chem.RemoveStereochemistry(copy)
    rdDepictor.Compute2DCoords(copy)
    return copy


def correspondence(upstream, selected):
    """Use one illustrative correspondence only for identical heavy-atom skeletons."""
    a, left = heavy_skeleton(upstream, include_metals=True)
    b, right = heavy_skeleton(selected, include_metals=True)
    if len(left) != len(right) or a.GetNumBonds() != b.GetNumBonds():
        return {}
    matches = a.GetSubstructMatches(b, uniquify=False, maxMatches=128)
    if not matches:
        return {}

    def differences(match):
        return sum(
            upstream.GetBondBetweenAtoms(
                left[match[edge.GetBeginAtomIdx()]], left[match[edge.GetEndAtomIdx()]]
            ).GetBondType()
            != selected.GetBondBetweenAtoms(
                right[edge.GetBeginAtomIdx()], right[edge.GetEndAtomIdx()]
            ).GetBondType()
            for edge in b.GetBonds()
        )

    match = min(matches, key=differences)
    mapping = {right[i]: left[j] for i, j in enumerate(match)}
    if len(mapping) == upstream.GetNumAtoms() == selected.GetNumAtoms():
        for i, j in mapping.items():
            upstream.GetConformer().SetAtomPosition(
                j, selected.GetConformer().GetAtomPosition(i)
            )
    return mapping


def changed_bonds(row, coords, old, new, mapping):
    """Compare mapped nonmetal integer bonds with the selected single point."""
    cohort = row["wbo_analysis"]["cohort"]
    run: dict = next(
        (g for g in row["gxtb"] if g["cohort"] == cohort), {"wbo_pairs": []}
    )
    values = {(min(i, j), max(i, j)): w for i, j, w in run["wbo_pairs"]}
    for edge in new.GetBonds():
        i, j = edge.GetBeginAtomIdx(), edge.GetEndAtomIdx()
        if not (i in mapping and j in mapping):
            continue
        atoms = edge.GetBeginAtom(), edge.GetEndAtom()
        if any(atom.GetAtomicNum() in TM for atom in atoms):
            continue
        previous = old.GetBondBetweenAtoms(mapping[i], mapping[j])
        before = previous.GetBondTypeAsDouble()
        after = edge.GetBondTypeAsDouble()
        if before == after or not {before, after} <= {1, 2, 3}:
            continue
        a, b = sorted(atom.GetIntProp("xyz_index") for atom in atoms)
        pair = "-".join(sorted(atom.GetSymbol() for atom in atoms))
        x, y = (list(map(float, coords[k - 1].split()[1:])) for k in (a, b))
        data = (
            row["id"],
            a,
            b,
            pair,
            int(before),
            int(after),
            round(math.dist(x, y), 6),
            values.get((a, b)),
        )
        yield previous.GetIdx(), edge.GetIdx(), data


def caption(mol, key):
    composition = Counter(atom.GetSymbol() for atom in mol.GetAtoms())
    composition["H"] += sum(atom.GetTotalNumHs() for atom in mol.GetAtoms())
    charge = Chem.GetFormalCharge(mol)
    if key == "composition":
        return formula(composition)
    if key == "electronic_state":
        return f"Charge {charge:+d}   ·   {electrons(composition, charge)} electrons"
    graph, _ = heavy_skeleton(mol)
    if key == "connectivity":
        return f"Metal-free fragments {len(Chem.GetMolFrags(graph))}   ·   Heavy-atom bonds {graph.GetNumBonds()}"
    return f"{sum(atom.GetFormalCharge() != 0 for atom in mol.GetAtoms())} formally charged atoms"


def panel(mol, atoms, bonds, color):
    drawer = rdMolDraw2D.MolDraw2DSVG(500, 315)
    opts = drawer.drawOptions()
    opts.prepareMolsBeforeDrawing = False  # type: ignore[assignment]
    opts.clearBackground = False  # type: ignore[assignment]
    opts.maxFontSize = 24  # type: ignore[assignment]
    opts.padding = 0.08  # type: ignore[assignment]
    opts.setHighlightColour(color)
    drawer.DrawMolecule(mol, highlightAtoms=atoms, highlightBonds=bonds)
    drawer.FinishDrawing()
    return ET.fromstring(drawer.GetDrawingText())


def draw_pair(key, record, coords, reference):
    upstream = Chem.MolFromSmiles(
        record["original_smiles"], explicit_h_parser(sanitize=False)
    )
    for atom in reference.GetAtoms():
        atom.SetNoImplicit(True)
        atom.SetIntProp("xyz_index", atom.GetIdx() + 1)
    old, new = drawing_copy(upstream), drawing_copy(reference)
    mapping = correspondence(old, new)
    changes = list(changed_bonds(record, coords, old, new, mapping))
    # Prefer a change with a measured WBO and the greatest order difference.
    changes.sort(key=lambda r: (r[2][-1] is None, -abs(r[2][4] - r[2][5]), r[2][1:3]))
    captions = [caption(mol, key) for mol in (old, new)]
    bonds: list[list[int]] = [[], []]
    atoms: list[list[int]] = [[], []]
    if key == "bond_order" and changes:
        a, b, data = changes[0]
        bonds = [[a], [b]]
        _, i, j, pair, before, after, _, wbo = data
        symbols = [reference.GetAtomWithIdx(k - 1).GetSymbol() for k in (i, j)]
        name = f"{symbols[0]}{i}–{symbols[1]}{j}"
        captions = [f"{pair} bond order {before}", f"{name} bond order {after}"]
        if wbo is not None:
            captions[1] += f"   ·   WBO {wbo:.3f}"
    else:
        for i, j in mapping.items():
            x, y = old.GetAtomWithIdx(j), new.GetAtomWithIdx(i)
            if key in ("composition", "connectivity"):
                changed = x.GetTotalNumHs() != y.GetTotalNumHs()
            else:
                changed = x.GetFormalCharge() != y.GetFormalCharge()
            if changed:
                atoms[0].append(j)
                atoms[1].append(i)
    canvas = ET.Element(
        f"{{{SVG}}}svg", width="1040", height="470", viewBox="0 0 1040 470"
    )
    ET.SubElement(canvas, "rect", width="1040", height="470", fill="white")
    ET.SubElement(canvas, "rect", width="1040", height="50", fill="#eaf0f2")
    ET.SubElement(canvas, "path", d="M520 65V448", stroke="#dce4e6")

    def label(x, y, text, color, size):
        element = ET.SubElement(canvas, "text", x=str(x), y=str(y), fill=color)
        element.set("font-family", "DejaVu Sans, Arial, sans-serif")
        element.set("font-size", str(size))
        element.set("font-weight", "bold")
        element.set("text-anchor", "middle")
        element.text = text

    label(520, 33, f"{record['id']}    ·    {LABELS[key]}", "#17374a", 22)
    for k, mol in enumerate((old, new)):
        title, ink, tint = (
            ("Upstream tmQMg", "#914218", (1.0, 0.80, 0.65)),
            ("tmQMg-Corrected", "#007362", (0.64, 0.88, 0.83)),
        )[k]
        x = 260 + 520 * k
        label(x, 84, title, ink, 20)
        drawing = panel(mol, atoms[k], bonds[k], tint)
        drawing.set("x", str(x - 250))
        drawing.set("y", "95")
        canvas.append(drawing)
        label(x, 442, captions[k], "#17374a", min(17, 740 // len(captions[k])))
    return canvas, captions, [item[2] for item in changes]


def draw_examples(root, manifest, issues):
    shortlist, selected = candidates(root, manifest, issues)
    figures = root / "evidence/figures"
    tables = root / "evidence/tables"
    figures.mkdir(exist_ok=True, parents=True)
    chosen = set()
    index = []
    bonds = {}
    for item, changes in render_cases(figures, issues, selected):
        index.append(item)
        bonds[item[1]] = changes
        print(item[0], item[1], item[-1])
    for key in LABELS:
        options = sorted(shortlist.get(key, []), key=lambda case: case in chosen)
        if not options:
            continue
        case = options[0]
        canvas, captions, rows = draw_pair(key, *selected[case])
        for alternative in options[1:]:
            if key != "bond_order" or rows:
                break
            candidate = draw_pair(key, *selected[alternative])
            if candidate[2]:
                case = alternative
                canvas, captions, rows = candidate
        chosen.add(case)
        name = f"example-{key}.svg"
        ET.ElementTree(canvas).write(
            figures / name, encoding="utf-8", xml_declaration=True
        )
        index.append((key, case, *captions, name))
        bonds[case] = rows
        print(key, case, name)
    with (tables / "examples.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("category", "id", "upstream", "reference", "figure"))
        writer.writerows(index)
    with (tables / "example-bonds.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            (
                "id",
                "xyz_i",
                "xyz_j",
                "element_pair",
                "upstream_order",
                "released_order",
                "distance_A",
                "gxtb_WBO",
            )
        )
        for rows in bonds.values():
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    root = parser.parse_args().root
    manifest = json.loads((root / "manifest.json").read_bytes())
    draw_examples(root, manifest, read_issues(root))


if __name__ == "__main__":
    main()
