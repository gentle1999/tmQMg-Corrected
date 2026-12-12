"""Keep the illustrated upstream comparisons tied to the released records."""

import csv
import io
import json
import math
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
with patch.object(sys, "path", [str(ROOT / "scripts"), *sys.path]):
    from case_studies import CASES, SITES, order
    from dataset import explicit_h_parser


def table(name):
    with (ROOT / "evidence/tables" / name).open() as f:
        return list(csv.DictReader(f))


def records(case):
    parts = json.loads((ROOT / "manifest.json").read_bytes())["parts"]
    part = next(p for p in parts if p["first"] <= case <= p["last"])
    with (ROOT / part["metadata"]).open() as stream:
        row = next(json.loads(line) for line in stream if f'"id":"{case}"' in line)
    raw = (ROOT / part["sdf"]).read_bytes()
    data = next(b for b in raw.split(b"$$$$\n") if b.startswith(case.encode() + b"\n"))
    new = next(
        Chem.ForwardSDMolSupplier(
            io.BytesIO(data + b"$$$$\n"), sanitize=False, removeHs=False
        )
    )
    old = Chem.MolFromSmiles(row["original_smiles"], explicit_h_parser(sanitize=False))
    old.UpdatePropertyCache(strict=False)
    return row, old, new


class CaseStudyTests(unittest.TestCase):
    def test_illustrations_and_bond_table(self):
        issues = {r["id"]: r for r in table("upstream-issue-types.csv")}
        index = {r["id"]: r for r in table("examples.csv")}
        bonds = table("example-bonds.csv")
        for case, (category, _, left, right, _) in CASES.items():
            with self.subTest(case=case):
                self.assertTrue(issues[case][category])
                entry = index[case]
                self.assertEqual((entry["upstream"], entry["reference"]), (left, right))
                name = entry["figure"]
                graphic = ET.parse(ROOT / "evidence/figures" / name)
                labels = set(graphic.getroot().itertext())
                self.assertTrue(
                    {left, right, "Upstream tmQMg", "tmQMg-Corrected"} <= labels
                )
                for doc in ("README.md", "evidence/results.md"):
                    self.assertIn(f"figures/{name})", (ROOT / doc).read_text())
                row, _, mol = records(case)
                self.assertTrue(row["benchmark"])
                run = next(
                    g
                    for g in row["gxtb"]
                    if g["cohort"] == row["wbo_analysis"]["cohort"]
                )
                wbo = {(min(i, j), max(i, j)): v for i, j, v in run["wbo_pairs"]}
                rows = [b for b in bonds if b["id"] == case]
                self.assertEqual(len(rows), len(SITES[case]))
                for b in rows:
                    i, j = int(b["xyz_i"]), int(b["xyz_j"])
                    self.assertEqual(int(b["released_order"]), order(mol, i - 1, j - 1))
                    self.assertEqual(
                        float(b["gxtb_WBO"]) if b["gxtb_WBO"] else None, wbo.get((i, j))
                    )
                    xyz = mol.GetConformer()
                    self.assertAlmostEqual(
                        float(b["distance_A"]),
                        math.dist(
                            xyz.GetAtomPosition(i - 1), xyz.GetAtomPosition(j - 1)
                        ),
                        places=6,
                    )

    def test_input_discrepancies_and_formal_charges(self):
        row, old, new = records("ERULUB")
        self.assertEqual(
            (Chem.GetFormalCharge(old), Chem.GetFormalCharge(new), row["charge"]),
            (2, 0, 0),
        )
        self.assertEqual(sum(a.GetAtomicNum() for a in new.GetAtoms()), 302)
        _, old, new = records("ABEVAG")
        self.assertEqual(sum(a.GetTotalNumHs() for a in old.GetAtoms()), 30)
        self.assertEqual(sum(a.GetAtomicNum() == 1 for a in new.GetAtoms()), 15)
        _, old, new = records("RAWVAN")
        self.assertEqual(
            (len(Chem.GetMolFrags(old)), len(Chem.GetMolFrags(new))), (5, 1)
        )
        self.assertEqual(new.GetAtomWithIdx(0).GetFormalCharge(), 1)
        self.assertEqual(new.GetAtomWithIdx(2).GetFormalCharge(), -1)

    def test_terminal_borylenes_keep_neutral_covalent_double_bond(self):
        for case, center, boron, substituent in [
            ("HICJAH", 15, 1, 3),
            ("HICKOW", 1, 2, 13),
            ("LEGZOP", 1, 3, 2),
            ("ODAKUZ", 1, 23, 2),
        ]:
            with self.subTest(case=case):
                row, _, mol = records(case)
                limits = row["constraints"]
                self.assertEqual(limits["metal"], center)
                self.assertEqual(limits["metal_multiples"], [])
                self.assertNotIn(boron, limits["donors"])
                self.assertEqual(limits["valences"][boron - 1], 3)
                b = mol.GetAtomWithIdx(boron - 1)
                self.assertEqual(b.GetSymbol(), "B")
                self.assertEqual(b.GetFormalCharge(), 0)
                self.assertEqual(mol.GetAtomWithIdx(center - 1).GetFormalCharge(), 0)
                self.assertEqual(order(mol, center - 1, boron - 1), 2)
                self.assertEqual(order(mol, boron - 1, substituent - 1), 1)

    def test_alkylidenes_in_direct_mapped_and_source_free_records(self):
        for case, center, sites, metal_charge, before in [
            ("AGUXIK", 1, [5], 2, 2),
            ("CEZPAC", 1, [16, 40], 0, 1),
            ("ADASUX", 73, [47], 2, 0),
        ]:
            with self.subTest(case=case):
                row, _, mol = records(case)
                limits = row["constraints"]
                self.assertEqual(limits["metal"], center)
                self.assertEqual(limits["charges"][center - 1], metal_charge)
                self.assertEqual(Chem.GetFormalCharge(mol), row["charge"])
                self.assertEqual(limits["metal_multiples"], [])
                self.assertEqual(limits["paired_carbenes"], sites)
                self.assertEqual(json.loads(mol.GetProp("PAIRED_CARBENES")), sites)
                for site in sites:
                    self.assertNotIn(site, limits["donors"])
                    self.assertEqual(
                        mol.GetAtomWithIdx(site - 1).GetNumRadicalElectrons(), 0
                    )
                    self.assertEqual(mol.GetAtomWithIdx(site - 1).GetFormalCharge(), 0)
                    self.assertEqual(order(mol, center - 1, site - 1), 2)
                    if before == 2:
                        self.assertNotIn("assignment", row)
                    else:
                        edit = [*sorted((center, site)), before, 2]
                        self.assertIn(edit, row["assignment"]["edits"])

    def test_kaznii_pyridine_oxide_and_trioxorhenium(self):
        row, _, mol = records("KAZNII")
        limits = row["constraints"]
        self.assertEqual(limits["charges"][:7], [7, -2, -2, -2, -1, 1, -1])
        self.assertEqual(limits["charges"][9], 0)
        self.assertEqual(limits["metal_multiples"], [[2, 2], [3, 2], [4, 2]])
        self.assertEqual(limits["donors"], [2, 3, 4, 5, 7])
        self.assertEqual(order(mol, 4, 5), 1)
        self.assertEqual(
            [(i, j) for i, j in limits["unresolved"] if order(mol, i - 1, j - 1) == 2],
            [(6, 12), (8, 9), (10, 11)],
        )
        self.assertEqual(row["assignment"]["edits"], [])
        self.assertEqual(Chem.GetFormalCharge(mol), 0)

    def test_pi_contacts_in_written_graphs(self):
        for case, sites, doubles, net in [
            ("ABAZEK", [49, 52, 54], 1, -1),
            ("ADIXOA", [8, 9, 10, 11, 12], 2, -1),
            ("CEBKOM", [5, 6, 7, 8, 9], 2, -1),
            ("CEGGAW", [3, 4, 5], 2, -2),
        ]:
            with self.subTest(case=case):
                row, _, mol = records(case)
                self.assertEqual(row["assignment"]["mapping"], "none")
                center = row["constraints"]["metal"] - 1
                atoms = [mol.GetAtomWithIdx(i - 1) for i in sites]
                self.assertEqual(sum(a.GetFormalCharge() for a in atoms), net)
                for atom in atoms:
                    edge = mol.GetBondBetweenAtoms(center, atom.GetIdx())
                    self.assertEqual(edge.GetBondType(), Chem.BondType.DATIVE)
                    self.assertEqual(edge.GetEndAtomIdx(), center)
                self.assertEqual(
                    sum(
                        b.GetBondType() == Chem.BondType.DOUBLE
                        and b.GetBeginAtomIdx() + 1 in sites
                        and b.GetEndAtomIdx() + 1 in sites
                        for b in mol.GetBonds()
                    ),
                    doubles,
                )

    def test_ionic_donors_in_written_graphs(self):
        for case, metal_charge, sites in [
            ("JEGLOA", 2, [3, 4]),
            ("DEFWIY", 1, [13, 38]),
            ("ERULUB", 4, [2, 24, 28, 32]),
            ("ABEVAG", 3, [2, 3, 4]),
            ("CUDBOU", 2, [2, 7]),
            ("RAWVAN", 1, [3]),
        ]:
            with self.subTest(case=case):
                _, _, mol = records(case)
                self.assertEqual(mol.GetAtomWithIdx(0).GetFormalCharge(), metal_charge)
                for site in sites:
                    edge = mol.GetBondBetweenAtoms(0, site - 1)
                    self.assertEqual(edge.GetBondType(), Chem.BondType.DATIVE)
                    self.assertEqual(edge.GetEndAtomIdx(), 0)
                    self.assertEqual(edge.GetBeginAtom().GetFormalCharge(), -1)

    def test_side_on_carbonyl_keeps_both_contacts_and_records_the_inference(self):
        for case, carbon, oxygen, attached, order in [
            ("HETFER", 14, 3, 7, 1),
            ("NACPAI", 7, 6, 16, 1),
            ("GILYAB", 2, 3, 16, 1),
            ("FONJAT", 20, 4, 5, 2),
        ]:
            with self.subTest(case=case):
                row, _, mol = records(case)
                edits = row["assignment"]["edits"]
                self.assertIn([*sorted((carbon, attached)), 0, order], edits)
                self.assertIn([*sorted((oxygen, carbon)), 3, 2], edits)
                if order == 1:
                    self.assertIn([1, attached, 1, 0], edits)
                    self.assertIsNone(mol.GetBondBetweenAtoms(0, attached - 1))
                for i, q in ((carbon, order - 2), (oxygen, 0)):
                    bond = mol.GetBondBetweenAtoms(0, i - 1)
                    self.assertEqual(bond.GetBondType(), Chem.BondType.DATIVE)
                    self.assertEqual(bond.GetEndAtomIdx(), 0)
                    self.assertEqual(bond.GetBeginAtom().GetFormalCharge(), q)
