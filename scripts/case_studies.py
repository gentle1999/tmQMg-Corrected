"""Render the six upstream case studies on the current SDF conformers."""

import math
import xml.etree.ElementTree as ET

import numpy as np
from rdkit import Chem
from rdkit_dof import DofDrawSettings, MolsToDofSvgAnimation, MolToDofImage

from dataset import explicit_h_parser
from ligand_edits import heavy_skeleton

# Each case must still pass its corresponding direct check. The site numbers
# below are one-based XYZ indices, including H, in the current reference.
CASES = {
    "DEFWIY": (
        "bond_order",
        "Two alkynyl C–C bonds",
        "2 × C–C · C13 and C38 each −3",
        "2 × C≡C · C13 and C38 each −1",
        (0, 25, 4),
    ),
    "JEGLOA": (
        "connectivity",
        "Methyl groups bonded to selenium",
        "One methyl group detached from Se",
        "Both methyl groups bonded to Se",
        (-133, 60, 143),
    ),
    "RAWVAN": (
        "connectivity",
        "Chlorine–oxygen connectivity",
        "One Cl–O bond · three isolated O²⁻",
        "Four Cl–O bonds · O3⁻ → Ag⁺",
        (0, -30, 0),
    ),
    "ERULUB": (
        "electronic_state",
        "Charge and electron count",
        "Charge +2 · 300 electrons",
        "Charge 0 · 302 electrons",
        (-116, 10, 0),
    ),
    "ABEVAG": (
        "composition",
        "Hydrogen count across five ligands",
        "5 × CH₃–CH₂–NH · 30 H in total",
        "5 × CH₃–C≡N · 15 H, matching XYZ",
        (25, 5, 30),
    ),
    "CUDBOU": (
        "alternating_charges",
        "Alternating charges on four ring carbons",
        "C10⁻, C12⁺, C14⁻, C16⁺",
        "C10=C12–C14=C16 · all four neutral",
        (-178, 3, 0),
    ),
}

# Each row gives XYZ sites and expected written orders (0 absent, 9 directed).
# Validate the motifs before rendering so stale captions cannot mask a change.
SITES = {
    "DEFWIY": [(1, 13, 9, 9), (1, 38, 9, 9), (13, 14, 1, 3), (38, 39, 1, 3)],
    "JEGLOA": [(1, 3, 9, 9), (1, 4, 9, 9), (2, 11, 0, 1), (2, 15, 1, 1)],
    "RAWVAN": [(1, 3, 0, 9), (2, 3, 1, 1), *((2, i, 0, 1) for i in (4, 5, 6))],
    "ERULUB": [
        (2, 3, 2, 2),
        (2, 4, 2, 2),
        *((1, i, 9, 9) for i in (2, 7, 8, 24, 28, 32)),
    ],
    "ABEVAG": [(i, j, 1, 3) for i, j in enumerate((10, 15, 20, 25, 30), 5)],
    "CUDBOU": [
        (7, 8, 1, 2),
        (8, 10, 1, 1),
        (10, 12, 1, 2),
        (12, 14, 1, 1),
        (14, 16, 1, 2),
        (7, 16, 1, 1),
    ],
}
# One-based XYZ indices for the labeled insets.
DETAIL_SITES = {
    "CUDBOU": ("Ring detail", (7, 8, 10, 12, 14, 16)),
    "ERULUB": ("Pt–S and S=O", (1, 2, 3, 4)),
    "DEFWIY": ("Au–alkynyl detail", (14, 13, 1, 38, 39)),
    "ABEVAG": ("Ligand detail", (1, 5, 10, 11)),
}
WIDE = {"ABEVAG", "DEFWIY"}
SETTINGS = DofDrawSettings(
    env_file=None, min_alpha=0.58, atom_colors={1: (0.30, 0.35, 0.39)}
)
SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)


def element(name, **attrs):
    return ET.Element(f"{{{SVG}}}{name}", {k: str(v) for k, v in attrs.items()})


def label(x, y, value, size, weight="normal", color="#1f3645"):
    obj = element("text", x=x, y=y, fill=color)
    obj.set(
        "font-family",
        "DejaVu Sans, Arial, sans-serif",
    )
    obj.set("font-size", str(size))
    obj.set("font-weight", weight)
    obj.text = value
    return obj


def order(mol, i, j):
    bond = mol.GetBondBetweenAtoms(i, j)
    if not bond:
        return 0
    return (
        9 if bond.GetBondType() == Chem.BondType.DATIVE else bond.GetBondTypeAsDouble()
    )


def align(case, old, new):
    """Match heavy atoms solely for display. Never edit either graph."""
    before, _ = heavy_skeleton(old, include_metals=True)
    after, _ = heavy_skeleton(new, include_metals=True)
    lookup = {a.GetIntProp("xyz_index"): a.GetIdx() for a in new.GetAtoms()}
    # Equivalent methyls and O sites need a representative correspondence.
    # Remove only the documented missing contacts from the matching copy.
    for a, b, prior, _ in SITES[case]:
        if prior == 0:
            after.RemoveBond(lookup[a], lookup[b])
    if (
        before.GetNumAtoms() != after.GetNumAtoms()
        or before.GetNumBonds() != after.GetNumBonds()
    ):
        raise ValueError(f"{case}: unexpected skeleton difference")
    matches = before.GetSubstructMatches(after, uniquify=False, maxMatches=4096)
    if not matches:
        raise ValueError(f"{case}: cannot align upstream to XYZ")

    edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in after.GetBonds()]

    def score(match):
        return sum(
            order(old, match[i], match[j]) != order(new, i, j) for i, j in edges
        ), match

    mapping = dict(enumerate(min(matches, key=score)))
    positions = new.GetConformer()
    if not positions.Is3D():
        raise ValueError(f"{case}: expected released 3D coordinates")
    conf = Chem.Conformer(old.GetNumAtoms())
    conf.Set3D(True)
    for i, j in mapping.items():
        conf.SetAtomPosition(j, positions.GetAtomPosition(i))
    old.RemoveAllConformers()
    old.AddConformer(conf)
    return mapping


def hydrogen_neighbors(atom):
    return [a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum() == 1]


def upstream_on_xyz(old, new, target, mapping):
    # Materialize only hydrogen sites present in the source XYZ. Excess SMILES
    # valence stays on the parent atom and never receives a position.
    hydrogens_by_parent = {}
    for i, j in mapping.items():
        xyz_idx = new.GetAtomWithIdx(i).GetIntProp("xyz_index") - 1
        actual_h = hydrogen_neighbors(target.GetAtomWithIdx(xyz_idx))
        if actual_h:
            hydrogens_by_parent[j] = actual_h
    mol = Chem.RWMol(
        Chem.AddHs(old, onlyOnAtoms=list(hydrogens_by_parent), addCoords=False)
    )
    conf = mol.GetConformer()
    xyz = target.GetConformer()
    excess = []
    for j, xyz_neighbors in hydrogens_by_parent.items():
        added_h = hydrogen_neighbors(mol.GetAtomWithIdx(j))
        if len(added_h) < len(xyz_neighbors):
            raise ValueError(f"Ambiguous H correspondence at SMILES atom {j + 1}")
        for idx, xyz_idx in zip(added_h, xyz_neighbors, strict=False):
            conf.SetAtomPosition(idx, xyz.GetAtomPosition(xyz_idx))
        excess.extend(added_h[len(xyz_neighbors) :])
    for idx in sorted(excess, reverse=True):
        mol.RemoveAtom(idx)
    mol.UpdatePropertyCache(strict=False)
    for atom in mol.GetAtoms():
        count = atom.GetNumImplicitHs()
        if count:
            subscript = f"<sub>{count}</sub>" if count > 1 else ""
            atom.SetProp("atomLabel", f"{atom.GetSymbol()}H{subscript}")
    if mol.GetNumAtoms() != target.GetNumAtoms():
        raise ValueError("Each displayed atom must have an XYZ position")
    return mol


def viewing_frames(mol, target, angles):
    coordinates = mol.GetConformer().GetPositions()
    heavy = [a.GetIdx() for a in target.GetAtoms() if a.GetAtomicNum() != 1]
    center = target.GetConformer().GetPositions()[heavy].mean(axis=0)
    x, y, z = (coordinates - center).T
    yaw, pitch, roll = np.deg2rad(angles)
    x, z = np.cos(yaw) * x + np.sin(yaw) * z, -np.sin(yaw) * x + np.cos(yaw) * z
    y, z = np.cos(pitch) * y - np.sin(pitch) * z, np.sin(pitch) * y + np.cos(pitch) * z
    x, y = np.cos(roll) * x - np.sin(roll) * y, np.sin(roll) * x + np.cos(roll) * y
    frames = []
    for phase in np.linspace(0, 2 * np.pi, 24, endpoint=False):
        angle = np.deg2rad(22) * np.sin(phase)
        positions = np.column_stack(
            (
                x * np.cos(angle) + z * np.sin(angle),
                y,
                -x * np.sin(angle) + z * np.cos(angle),
            )
        )
        frames.append(positioned_copy(mol, positions))
    return frames


def positioned_copy(mol, positions):
    frame = Chem.Mol(mol)
    for idx, point in enumerate(positions):
        frame.GetConformer().SetAtomPosition(idx, point)
    return frame


def site_detail(frame, indices, color, labels=None, width=235):
    # Preserve isolated atoms, including disconnected upstream oxygens.
    detail = Chem.RWMol(frame)
    for index, name in (labels or {}).items():
        atom = detail.GetAtomWithIdx(index)
        charge = atom.GetFormalCharge()
        if charge:
            magnitude = str(abs(charge)) if abs(charge) > 1 else ""
            sign = "+" if charge > 0 else "-"
            atom.SetProp("atomLabel", f"{name}<sup>{magnitude}{sign}</sup>")
        else:
            atom.SetProp("atomLabel", name)
    for idx in reversed(range(frame.GetNumAtoms())):
        if idx not in indices:
            detail.RemoveAtom(idx)
    for atom in detail.GetAtoms():
        atom.SetNoImplicit(True)
    detail.UpdatePropertyCache(strict=False)
    return ET.fromstring(
        MolToDofImage(
            detail,
            size=(width, 125),
            return_image=False,
            settings=SETTINGS,
            highlightAtoms=list(range(detail.GetNumAtoms())),
            highlightBonds=list(range(detail.GetNumBonds())),
            highlightColor=color,
            prepareMolsBeforeDrawing=False,
            clearBackground=False,
            maxFontSize=19,
        )
    )


def draw(case, metadata, target):
    for atom in target.GetAtoms():
        atom.SetIntProp("xyz_index", atom.GetIdx() + 1)
    target.UpdatePropertyCache(strict=False)
    h = Chem.RemoveHsParameters()
    h.updateExplicitCount = True  # type: ignore[assignment]
    new = Chem.RemoveHs(target, h, sanitize=False)
    params = explicit_h_parser(sanitize=False)
    old = Chem.MolFromSmiles(metadata["original_smiles"], params)
    old.UpdatePropertyCache(strict=False)
    old = Chem.RemoveHs(old, h, sanitize=False)
    for mol in (old, new):
        Chem.RemoveStereochemistry(mol)
        mol.UpdatePropertyCache(strict=False)
    mapping = align(case, old, new)
    upstream = upstream_on_xyz(old, new, target, mapping)
    implicit_h = sum(a.GetNumImplicitHs() for a in upstream.GetAtoms())
    if implicit_h != (15 if case == "ABEVAG" else 0):
        raise ValueError(f"{case}: unexpected upstream implicit H count {implicit_h}")
    rows = []
    atoms: list[set[int]] = [set(), set()]
    bonds: list[list[int]] = [[], []]

    lookup = {a.GetIntProp("xyz_index"): mapping[a.GetIdx()] for a in new.GetAtoms()}
    run = next(
        g for g in metadata["gxtb"] if g["cohort"] == metadata["wbo_analysis"]["cohort"]
    )
    wbo = {(min(a, b), max(a, b)): v for a, b, v in run["wbo_pairs"]}
    conf = target.GetConformer()
    for a, b, prior, current in SITES[case]:
        u, v = lookup[a], lookup[b]
        before, after = order(old, u, v), order(target, a - 1, b - 1)
        if (before, after) != (prior, current):
            raise ValueError(f"{case}: site {a}–{b} has orders {before}, {after}")
        atoms[0].update([u, v])
        atoms[1].update([a - 1, b - 1])
        if before:
            bonds[0].append(old.GetBondBetweenAtoms(u, v).GetIdx())
        bonds[1].append(target.GetBondBetweenAtoms(a - 1, b - 1).GetIdx())
        elements = sorted(target.GetAtomWithIdx(k - 1).GetSymbol() for k in (a, b))
        distance = math.dist(conf.GetAtomPosition(a - 1), conf.GetAtomPosition(b - 1))
        rows.append(
            (
                case,
                a,
                b,
                "-".join(elements),
                int(before),
                int(after),
                round(distance, 6),
                wbo.get((a, b)),
            )
        )
    for i, j in mapping.items():
        if (
            new.GetAtomWithIdx(i).GetFormalCharge()
            != old.GetAtomWithIdx(j).GetFormalCharge()
        ):
            atoms[0].add(j)
            atoms[1].add(new.GetAtomWithIdx(i).GetIntProp("xyz_index") - 1)
    panels = []
    details = []
    for k, mol in enumerate((upstream, target)):
        color = (0.68, 0.27, 0.07, 1) if k == 0 else (0.015, 0.44, 0.39, 1)
        frames = viewing_frames(mol, target, CASES[case][4])
        if case == "RAWVAN":
            cl = next(a for a in new.GetAtoms() if a.GetSymbol() == "Cl")
            site = [cl, *cl.GetNeighbors()]
            indices = {
                mapping[a.GetIdx()] if k == 0 else a.GetIntProp("xyz_index") - 1
                for a in site
            }
            details.append(site_detail(frames[0], indices, color))
        if case in DETAIL_SITES:
            _, xyz_indices = DETAIL_SITES[case]
            site_labels = {}
            for atom in new.GetAtoms():
                xyz_id = atom.GetIntProp("xyz_index")
                if xyz_id in xyz_indices:
                    idx = mapping[atom.GetIdx()] if k == 0 else xyz_id - 1
                    site_labels[idx] = (
                        atom.GetSymbol()
                        if case == "DEFWIY"
                        else f"{atom.GetSymbol()}{xyz_id}"
                    )
                    if case == "ABEVAG":
                        site_labels[idx] = {
                            1: "La",
                            5: "NH" if k == 0 else "N",
                            10: "CH<sub>2</sub>" if k == 0 else "C",
                            11: "CH<sub>3</sub>",
                        }[xyz_id]
            width = 325 if case in WIDE else 235
            details.append(
                site_detail(frames[0], site_labels.keys(), color, site_labels, width)
            )
        svg = MolsToDofSvgAnimation(
            frames,
            duration=[850] + [110] * (len(frames) - 1),
            size=(460, 295),
            return_image=False,
            settings=SETTINGS,
            highlightAtomLists=[sorted(atoms[k])] * len(frames),
            highlightBondLists=[bonds[k]] * len(frames),
            highlightColor=color,
            padding=0.05,
            maxFontSize=17,
            bondLineWidth=2.2,
            flagCloseContactsDist=0,
            clearBackground=False,
            prepareMolsBeforeDrawing=False,
        )
        panels.append(ET.fromstring(svg))
    return panels, sorted(rows), details


def render_cases(figures, issues, selected):
    for case, (category, title, left, right, _) in CASES.items():
        if category not in issues.get(case, ()):
            raise ValueError(f"{case}: missing {category} in current issue table")
        metadata, _, mol = selected[case]
        panels, changes, details = draw(case, metadata, mol)
        height = 528 if details else 398
        canvas = element("svg", width=960, height=height, viewBox=f"0 0 960 {height}")
        canvas.append(element("rect", width=960, height=height, fill="white"))
        canvas.append(element("rect", x=0, y=0, width=960, height=40, fill="#eaf0f2"))
        canvas.append(
            label(
                16,
                27,
                f"{case}  ·  {title}",
                20,
                "bold",
            )
        )
        for panel, x, name, caption, color in zip(
            panels,
            (10, 490),
            ("Upstream tmQMg", "tmQMg-Corrected"),
            (left, right),
            ("#914218", "#007362"),
            strict=True,
        ):
            canvas.append(label(x + 12, 66, name, 18, "bold", color))
            panel.set("x", str(x))
            panel.set("y", "70")
            canvas.append(panel)
            text = label(x + 230, height - 15, caption, 18, "bold", color)
            text.set("text-anchor", "middle")
            canvas.append(text)
        for x, detail in zip((10, 490), details, strict=False):
            caption = (
                DETAIL_SITES[case][0] if case in DETAIL_SITES else "Cl and four O atoms"
            )
            canvas.append(label(x + 22, 387, caption, 15))
            detail.set("x", str(x + (122 if case in WIDE else 155)))
            detail.set("y", "360")
            canvas.append(detail)

        name = f"{case.lower()}-3d.svg"
        ET.ElementTree(canvas).write(
            figures / name, encoding="utf-8", xml_declaration=True
        )
        yield (category, case, left, right, name), changes
