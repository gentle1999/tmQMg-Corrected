"""Exercise ligand assignments against small, independently specified graphs."""

import sys
import unittest
from collections import Counter
from io import BytesIO
from pathlib import Path
from unittest.mock import patch

from rdkit import Chem

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    from check_source import audit_graph
    from infer import complete
    from ligand_states import resolve
    from rebuild import export, solve
    from validate import check_graph


def build_no(raw, wbo=1.66):
    formula = "Fe1 N1 O1"
    row = {
        "id": "TEST",
        "charge": 0,
        "multiplicity": 1,
        "gxtb": [],
        "xyz_sha256": "b" * 64,
        "csd_input": {"sha256": "c" * 64, "formula": formula},
        "original_smiles": "",
    }
    if wbo is not None:
        row["gxtb"].append(
            {"cohort": "main", "wbo_pairs": [[2, 3, wbo]], "wbo_sha256": "a" * 64}
        )
    xyz = [b"Fe 0 0 0", b"N 1.7 0 0", b"O 2.89 0 0"]
    src = {"smiles_csd_api": raw, "formula_heaviest_fragment": formula}
    block, digest = solve(row, [line.decode().split() for line in xyz], src)
    return row, xyz, block, digest


class NitrosylTests(unittest.TestCase):
    def test_rebuild_preserves_source_orders_in_audit_and_balances_no_plus(self):
        for raw, multiples, original in [
            ("O=N=[Fe]", [[2, 2]], 2),
            ("[Fe]N=O", [], 2),
            ("[Fe][N+][O-]", [], 1),
        ]:
            with self.subTest(raw=raw):
                row, xyz, block, digest = build_no(raw)
                limits = row["constraints"]
                self.assertEqual(limits["metal_multiples"], multiples)
                self.assertEqual(limits["charges"], [-1, 0, 1])
                self.assertEqual(limits["donors"], [2])
                assignment = row["assignment"]
                self.assertEqual(assignment["reason"], "ligand_state")
                self.assertEqual(assignment["edits"], [[2, 3, original, 3]])
                self.assertEqual(
                    assignment["detail"]["ligand_states"],
                    [
                        {
                            "kind": "nitrosyl",
                            "atoms": [1, 2, 3],
                            "angle_deg": 180.0,
                            "no_angstrom": 1.19,
                            "no_wbo": 1.66,
                        }
                    ],
                )
                check_graph(BytesIO(export(row, block, digest).encode()), row, xyz, 1)
                mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
                audit_graph(row, ["Fe", "N", "O"], raw, mol, Counter())

    def test_validation_recomputes_each_measurement(self):
        for key in ("angle_deg", "no_angstrom", "no_wbo"):
            with self.subTest(key=key):
                row, xyz, block, digest = build_no("O=N=[Fe]")
                row["assignment"]["detail"]["ligand_states"][0][key] -= 0.01
                stream = BytesIO(export(row, block, digest).encode())
                with self.assertRaisesRegex(ValueError, "invalid nitrosyl"):
                    check_graph(stream, row, xyz, 1)

    def test_metal_multiple_exception_needs_a_recorded_nitrosyl(self):
        raw = "O=N=[Fe]"
        row, _, block, _ = build_no(raw)
        row["assignment"]["detail"].clear()
        mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
        with self.assertRaisesRegex(ValueError, "invalid multiple-bond donor"):
            audit_graph(row, ["Fe", "N", "O"], raw, mol, Counter())

    def test_linear_geometry_alone_does_not_override_the_source(self):
        for wbo in (None, 1.25, 2.25):
            with self.subTest(wbo=wbo):
                row, *_ = build_no("[Fe]N=O", wbo)
                self.assertNotIn("assignment", row)
                self.assertEqual(row["constraints"]["charges"], [1, -1, 0])

    def test_long_or_already_triple_no_is_unchanged(self):
        for x, order, charges in [(2.96, 2, [1, -1, 0]), (2.89, 3, [-1, 0, 1])]:
            with self.subTest(x=x):
                atoms = [["Fe", 0, 0, 0], ["N", 1.7, 0, 0], ["O", x, 0, 0]]
                orders = {(1, 2): 9, (2, 3): order}
                states = resolve(
                    "TEST", atoms, 1, orders, charges, {(2, 3): 1.66}, mapped=True
                )
                self.assertEqual(states, [])
                self.assertEqual(orders[2, 3], order)

    def test_only_the_near_linear_site_changes_in_a_dinitrosyl(self):
        atoms = [
            ["Fe", 0, 0, 0],
            ["N", 1.7, 0, 0],
            ["O", 2.83, 0.36, 0],
            ["N", -1.7, 0, 0],
            ["O", -2.6, 0.76, 0],
        ]
        orders = {(1, 2): 9, (2, 3): 2, (1, 4): 9, (4, 5): 2}
        charges = [2, -1, 0, -1, 0]
        values = {(2, 3): 1.66, (4, 5): 1.8}
        states = resolve("TEST", atoms, 1, orders, charges, values, mapped=True)
        self.assertEqual([s["atoms"] for s in states], [[1, 2, 3]])
        self.assertEqual((orders[2, 3], orders[4, 5]), (3, 2))
        self.assertEqual(charges, [2, 0, 1, -1, 0])


def refine(symbols, orders, charges, values, *, mapped=False):
    atoms = [[s, 0, 0, 0] for s in symbols.split()]
    return resolve("TEST", atoms, 1, orders, charges, values, mapped=mapped)


class LigandStateTests(unittest.TestCase):
    def test_carbene_keeps_stronger_cn_double_bond_only_for_inference(self):
        orders = {(1, 3): 9, (2, 3): 2, (3, 4): 2}
        charges = [0, 1, 0, 1]
        values = {(2, 3): 1.30, (3, 4): 1.31}
        self.assertEqual(refine("Pd N C N", orders, charges, values, mapped=True), [])
        changes = refine("Pd N C N", orders, charges, values)
        self.assertEqual(changes, [{"kind": "carbene", "atoms": [4, 3, 2]}])
        self.assertEqual(orders, {(1, 3): 9, (2, 3): 1, (3, 4): 2})
        self.assertEqual(charges, [0, 0, -1, 1])

    def test_nitrite_and_nitro_differ_at_nitrogen(self):
        for kind, nitrogen in [("nitrite", 0), ("nitro", 1)]:
            with self.subTest(kind=kind):
                orders = {(1, 2): 9, (2, 3): 2, (3, 4): 2}
                symbols = "Cd O N O"
                charges = [0, 0, 1, 0]
                if kind == "nitro":
                    orders[3, 5] = 1
                    symbols += " C"
                    charges.append(0)
                values = {(2, 3): 1.46, (3, 4): 1.47}
                changes = refine(symbols, orders, charges, values)
                self.assertEqual(changes, [{"kind": kind, "atoms": [4, 3, 2]}])
                self.assertEqual((orders[2, 3], orders[3, 4]), (1, 2))
                self.assertEqual(charges[1:4], [-1, nitrogen, 0])

    def test_beta_diketonate_compares_both_cc_and_co_orders(self):
        orders = {
            (1, 2): 9,
            (1, 6): 9,
            (2, 3): 2,
            (3, 4): 1,
            (4, 5): 1,
            (5, 6): 2,
            (3, 7): 1,
            (4, 8): 1,
            (5, 9): 1,
        }
        charges = [0, 0, 0, 1, 0, 0, 0, 0, 0]
        values = {(2, 3): 1.55, (3, 4): 1.41, (4, 5): 1.38, (5, 6): 1.45}
        changes = refine("Pt O C C C O H H H", orders, charges, values)
        self.assertEqual(changes, [{"kind": "beta_diketonate", "atoms": [4, 5, 6]}])
        self.assertEqual([orders[i, i + 1] for i in range(2, 6)], [2, 1, 2, 1])
        self.assertEqual(charges, [0, 0, 0, 0, 0, -1, 0, 0, 0])

    def test_triiodide_corrects_only_the_central_charge(self):
        orders = {(1, 2): 9, (2, 3): 1, (3, 4): 1}
        charges = [0, 0, 1, 0]
        changes = refine("Cu I I I", orders, charges, {}, mapped=True)
        self.assertEqual(changes, [{"kind": "triiodide", "atoms": [2, 3, 4]}])
        self.assertEqual(charges, [0, 0, -1, 0])
        self.assertEqual(orders, {(1, 2): 9, (2, 3): 1, (3, 4): 1})

    def test_periodate_keeps_six_iodine_oxygen_bonds(self):
        atoms = [
            ["Ru", 3.6, 0, 0],
            ["I", 0, 0, 0],
            ["O", 1.8, 0, 0],
            ["O", -1.8, 0, 0],
            ["O", 0, 1.8, 0],
            ["O", 0, -1.8, 0],
            ["O", 0, 0, 1.8],
            ["O", 0, 0, -1.8],
        ]
        source = {
            "smiles_csd_api": "[Ru]O[I](O)(O)(O)(O)=O",
            "formula_heaviest_fragment": "I1 O6 Ru1",
        }
        values = {(1, 3): 0.8, **{(2, i): 1.1 for i in range(3, 9)}}
        orders, limits, _, audit = complete(
            atoms, source, 0, values, "valence_check", {}
        )
        self.assertEqual(orders, {(2, i): 1 for i in range(3, 9)})
        self.assertEqual(limits["charges"][1], 1)
        self.assertEqual(audit["fragments"], 1)
        self.assertEqual(audit["edits"], [[2, 8, 2, 1]])

    def test_conjugated_dicarbon_requires_two_strong_outer_bonds(self):
        orders = {(1, 2): 9, (1, 5): 9, (2, 3): 1, (3, 4): 2, (4, 5): 1}
        charges = [0, -1, 0, 0, -1]
        values = {(2, 3): 1.61, (3, 4): 1.13, (4, 5): 1.4}
        self.assertEqual(refine("Fe O C C O", orders, charges, values), [])
        values[4, 5] = 1.58
        changes = refine("Fe O C C O", orders, charges, values)
        self.assertEqual(
            changes, [{"kind": "conjugated_dicarbon", "atoms": [2, 3, 4, 5]}]
        )
        self.assertEqual([orders[i, i + 1] for i in range(2, 5)], [2, 1, 2])
        self.assertEqual(charges, [0] * 5)
