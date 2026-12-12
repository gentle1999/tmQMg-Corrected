"""Check the source-first bond policy independently of the full dataset."""

import math
import sys
import unittest
from io import BytesIO
from pathlib import Path
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    from rebuild import export, solve
    from structure import Pending, reconstruct
    from validate import check_graph


def source(smiles, formula):
    return {"formula_heaviest_fragment": formula, "smiles_csd_api": smiles}


class RebuildTests(unittest.TestCase):
    def test_metal_multiple_order_retained_in_audit_with_ionic_donor_in_graph(self):
        for s, element, n in [
            ("N#[Re]Cl", "N", 3),
            ("O=[Re]Cl", "O", 2),
            ("S=[Re]Cl", "S", 2),
        ]:
            atoms = [["Re", 0, 0, 0], [element, 1.65, 0, 0], ["Cl", -2.2, 0, 0]]
            src = source(s, element + "1 Cl1 Re1")
            for values in ({}, {(1, 2): 0.2, (1, 3): 2.8}):
                orders, constraints, report = reconstruct(src, atoms, 0, values)
                self.assertEqual(orders, {})
                self.assertEqual(constraints["metal_multiples"], [[2, n]])
                self.assertEqual(constraints["donors"], [2, 3])
                self.assertEqual(constraints["charges"], [1 + n, -n, -1])
                self.assertEqual(constraints["source_to_xyz"], [2, 1, 3])
                self.assertEqual(report["observed"], 0)

    def test_neutral_metal_and_no_calculation(self):
        row = {"id": "TEST", "charge": 0, "multiplicity": 1, "gxtb": []}
        atoms = [["Ni", 0, 0, 0], ["C", 1.8, 0, 0], ["O", 2.95, 0, 0]]
        solve(row, atoms, source("[Ni]C#O", "C1 Ni1 O1"))
        self.assertEqual(row["status"], "retained")
        self.assertEqual(row["constraints"]["charges"], [0, -1, 1])
        self.assertIsNone(row["wbo_analysis"]["cohort"])
        with self.assertRaisesRegex(Pending, "missing_source"):
            solve(row, atoms, None)

    def test_ammonia_and_terminal_halide_donate_with_distinct_charges(self):
        atoms = [
            ["Ni", 0, 0, 0],
            ["N", 2, 0, 0],
            ["Cl", -2.2, 0, 0],
            ["H", 2.4, 0.9, 0],
            ["H", 2.4, -0.6, 0.75],
            ["H", 2.4, -0.6, -0.75],
        ]
        for halogen in ("F", "Cl", "Br", "I"):
            with self.subTest(halogen=halogen):
                atoms[2] = [halogen, -2.2, 0, 0]
                src = source(f"[NH3][Ni]{halogen}", f"{halogen}1 H3 N1 Ni1")
                orders, con, _ = reconstruct(src, atoms, 0, {})
                self.assertEqual(con["donors"], [2, 3])
                self.assertEqual(orders, {(2, 4): 1, (2, 5): 1, (2, 6): 1})
                self.assertEqual(con["charges"], [1, 0, -1, 0, 0, 0])
                self.assertEqual(con["valences"], [0, 3, 0, 1, 1, 1])

    def test_neutral_terminal_h_and_methyl_donor_keep_all_h_bonds(self):
        atoms = [
            ["Ni", 0, 0, 0],
            ["H", -1.5, 0, 0],
            ["C", 1.9, 0, 0],
            ["H", 2.3, 1, 0],
            ["H", 2.3, -0.5, 0.86],
            ["H", 2.3, -0.5, -0.86],
        ]
        src = source("[H][Ni]C", "C1 H4 Ni1")
        orders, con, _ = reconstruct(src, atoms, 0, {})
        self.assertEqual(orders, {(1, 2): 1, (3, 4): 1, (3, 5): 1, (3, 6): 1})
        self.assertEqual(con["donors"], [3])
        self.assertEqual(con["charges"], [1, 0, -1, 0, 0, 0])
        self.assertEqual(con["valences"], [1, 1, 3, 1, 1, 1])

    def test_alkylidene_double_bond_is_an_edit_only_for_a_source_single(self):
        xyz = [b"C 1.8 0 0", b"W 0 0 0", b"H 2.34 0.94 0", b"H 2.34 -0.94 0"]
        atoms = [line.decode().split() for line in xyz]
        formula = "C1 H2 W1"
        for raw in ("[W]=C", "[W][CH2]", "[W+2][CH2-2]"):
            with self.subTest(raw=raw):
                row = {
                    "id": "TEST",
                    "charge": 0,
                    "multiplicity": 1,
                    "gxtb": [],
                    "xyz_sha256": "a" * 64,
                    "csd_input": {"sha256": "b" * 64, "formula": formula},
                    "original_smiles": "",
                }
                block, digest = solve(row, atoms, source(raw, formula))
                limits = row["constraints"]
                self.assertEqual(limits["charges"], [0, 0, 0, 0])
                self.assertEqual(limits["valences"], [4, 2, 1, 1])
                self.assertEqual(limits["donors"], [])
                self.assertEqual(limits["metal_multiples"], [])
                self.assertEqual(limits["paired_carbenes"], [1])
                if raw == "[W]=C":
                    self.assertNotIn("assignment", row)
                else:
                    audit = row["assignment"]
                    self.assertEqual(audit["reason"], "ligand_state")
                    self.assertEqual(audit["edits"], [[1, 2, 1, 2]])
                    self.assertEqual(
                        audit["detail"]["ligand_states"],
                        [{"kind": "metal_carbon_double", "atoms": [2, 1]}],
                    )
                    if raw == "[W+2][CH2-2]":
                        self.assertEqual(audit["charges"], [[1, -2, 0], [2, 2, 0]])
                sdf = export(row, block, digest).encode()
                self.assertIn(b">  <PAIRED_CARBENES>\n[1]\n\n", sdf)
                self.assertNotIn(b"MOLGR_", sdf)
                check_graph(BytesIO(sdf), row, xyz, 2)
                with self.assertRaisesRegex(ValueError, "SDF properties"):
                    check_graph(
                        BytesIO(sdf.replace(b"\n[1]\n", b"\n[2]\n")), row, xyz, 2
                    )
                with self.assertRaisesRegex(ValueError, "singlet"):
                    export(row | {"multiplicity": 3}, block, digest)
                for sites in (None, [2], [True], [1, 1]):
                    if sites is None:
                        del limits["paired_carbenes"]
                    else:
                        limits["paired_carbenes"] = sites
                    rewritten = export(row, block, digest).encode()
                    with self.assertRaisesRegex(ValueError, "paired carbenes"):
                        check_graph(BytesIO(rewritten), row, xyz, 2)

    def test_carbyne_retains_the_trianionic_donor(self):
        atoms = [["W", 0, 0, 0], ["C", 1.8, 0, 0], ["H", 2.5, 0.8, 0]]
        orders, con, _ = reconstruct(source("[W]#C", "C1 H1 W1"), atoms, 0, {})
        self.assertEqual(orders, {(2, 3): 1})
        self.assertEqual(con["donors"], [2])
        self.assertEqual(con["metal_multiples"], [[2, 3]])
        self.assertEqual(con["charges"], [3, -3, 0])

    def test_carbonyl_donor_preserves_internal_triple(self):
        atoms = [["Ni", 0, 0, 0], ["C", 1.8, 0, 0], ["O", 2.95, 0, 0]]
        orders, con, _ = reconstruct(
            source("[Ni]C#O", "C1 Ni1 O1"), atoms, 0, {(2, 3): 1.04}
        )
        self.assertEqual(con["donors"], [2])
        self.assertEqual(orders, {(2, 3): 3})
        self.assertEqual(con["charges"], [0, -1, 1])

    def test_alkene_carbons_donate_without_becoming_pentavalent(self):
        atoms = [
            ["Pt", 0, 0, 0],
            ["C", 2, 0.7, 0],
            ["C", 2, -0.7, 0],
            ["H", 2, 1.25, 0.93],
            ["H", 2, 1.25, -0.93],
            ["H", 2, -1.25, 0.93],
            ["H", 2, -1.25, -0.93],
        ]
        orders, con, _ = reconstruct(source("[Pt]1C=C1", "C2 H4 Pt1"), atoms, 0, {})
        self.assertEqual(orders[2, 3], 2)
        self.assertEqual(con["donors"], [2, 3])
        self.assertEqual(con["charges"], [0] * 7)
        self.assertEqual(con["valences"], [0, 4, 4, 1, 1, 1, 1])

    def test_only_aromatic_bonds_follow_wbo(self):
        atoms = []
        for i in range(6):
            t = math.pi * i / 3
            atoms.append(["C", 1.4 * math.cos(t), 1.4 * math.sin(t), 0])
            if i:
                atoms.append(["H", 2.5 * math.cos(t), 2.5 * math.sin(t), 0])
        atoms.append(["Cu", 3.4, 0, 0])
        ring = [1, 2, 4, 6, 8, 10, 1]
        values = {
            tuple(sorted((i, j))): 1.9 if k % 2 else 1.1
            for k, (i, j) in enumerate(zip(ring[:-1], ring[1:], strict=True))
        }
        aromatic = source("c1ccccc1[Cu]", "C6 Cu1 H5")
        explicit = source("C1=CC=CC=C1[Cu]", "C6 Cu1 H5")
        opposite = {k: 3 - w for k, w in values.items()}
        with self.assertRaisesRegex(Pending, "missing_aromatic_wbo"):
            reconstruct(aromatic, atoms, 0, {})
        a, limits, report = reconstruct(aromatic, atoms, 0, values)
        b, _, _ = reconstruct(aromatic, atoms, 0, opposite)
        self.assertEqual(report["observed"], 6)
        self.assertEqual(len(limits["unresolved"]), 6)
        self.assertEqual({edge for edge in a if a[edge] != b[edge]}, set(values))
        self.assertEqual(
            reconstruct(explicit, atoms, 0, values),
            reconstruct(explicit, atoms, 0, opposite),
        )
