"""Input screens operate on source observations alone."""

import unittest
from collections import Counter

from scripts.input_checks import primary_spin, screen
from scripts.spin_inputs import SOURCES, _inventory


def _row(**fields):
    return {"id": "EXAMPLE", "charge": 0, "multiplicity": 1, **fields}


def _spin_record(multiplicity, source="TM-GSspin-1838"):
    info = SOURCES[source]
    return {
        "source": source,
        "data_doi": info.doi,
        "archive_sha256": info.archive_sha256,
        "table_sha256": info.table_sha256,
        "archive_member": f"{info.directory}/EXAMPLE.xyz",
        "source_xyz_sha256": "a" * 64,
        "input_xyz_sha256": "b" * 64,
        "source_h_histogram": {"Fe:0": 1, "N:2": 1},
        "input_h_histogram": {"Fe:0": 1, "N:2": 1},
        "refcode": "EXAMPLE",
        "total_charge": 0,
        "multiplicity": multiplicity,
    }


class InputChecks(unittest.TestCase):
    molecule = [
        ["Fe", "0", "0", "0"],
        ["N", "1.9", "0", "0"],
        ["H", "2.5", "0.8", "0"],
        ["H", "2.5", "-0.8", "0"],
    ]

    def test_no_evidence_does_not_assign_or_reject_a_spin(self):
        row = _row(other_data={"multiplicity": 5})
        self.assertEqual(primary_spin(row), {})
        self.assertIsNone(screen(row, self.molecule, None))

    def test_matching_conflicting_and_ambiguous_spin(self):
        singlet = _spin_record(1, "TM-GSspinPlus")
        triplet = _spin_record(3)
        row = _row(primary_spin={"records": [singlet]})
        self.assertIsNone(screen(row, self.molecule, None))
        row["primary_spin"]["records"].append(triplet)
        self.assertEqual(
            screen(row, self.molecule, None)[:2], ("pending", "spin_review")
        )
        row["primary_spin"]["records"] = [triplet]
        self.assertEqual(
            screen(row, self.molecule, None)[:2], ("excluded", "spin_mismatch")
        )
        triplet["source_h_histogram"] = {"Fe:1": 1, "N:1": 1}
        self.assertEqual(
            screen(row, self.molecule, None)[:2], ("pending", "spin_review")
        )

    def test_spin_binding(self):
        for key, value in {
            "archive_sha256": "c" * 64,
            "table_sha256": "d" * 64,
            "input_xyz_sha256": "e" * 64,
            "refcode": "OTHER",
            "total_charge": 1,
            "archive_member": "another.xyz",
            "unrelated": True,
        }.items():
            record = _spin_record(3) | {key: value}
            row = _row(primary_spin={"records": [record]}, xyz_sha256="b" * 64)
            with self.subTest(key=key), self.assertRaises(ValueError):
                primary_spin(row)

    def test_hydrogen_histogram_is_independent_of_atom_order(self):
        lines = [" ".join(a) for a in self.molecule]
        for atoms in (lines, lines[::-1]):
            xyz = ("4\n\n" + "\n".join(atoms)).encode()
            self.assertEqual(
                _inventory(xyz), (Counter(Fe=1, N=1, H=2), {"Fe:0": 1, "N:2": 1})
            )

    def test_hydrogen_shortfall_preempts_graph_inference(self):
        for label in ("[Fe].[NH3]", "[Fe].[NH2]", "API_smiles_missing", None):
            with self.subTest(label=label):
                source = {
                    "formula_heaviest_fragment": "Fe1 H3 N1",
                    "smiles_csd_api": label,
                }
                status, reason, detail = screen(_row(), self.molecule, source)
                self.assertEqual(
                    (status, reason), ("excluded", "missing_input_hydrogen")
                )
                self.assertEqual((detail["xyz_h"], detail["missing_h"]), (2, 1))

    def test_hydrogen_screen_matches_charge_and_heavy_atoms(self):
        source = {"formula_heaviest_fragment": "Fe1 H3 N1"}
        self.assertIsNone(screen(_row(charge=1), self.molecule, source))
        for formula in ("Fe1 H3 O1", "Fe1 H2 N1", "Fe1 H1 N1"):
            source["formula_heaviest_fragment"] = formula
            self.assertIsNone(screen(_row(), self.molecule, source))

    def test_single_boron_triangle_does_not_make_a_cage(self):
        atoms = [["B", "0", "0", "0"], ["B", "1.8", "0", "0"], ["C", "0.9", "1.4", "0"]]
        self.assertIsNone(screen(_row(), atoms, None))
        atoms.append(["B", "0.9", "0.4", "1.5"])
        self.assertEqual(screen(_row(), atoms, None)[:2], ("excluded", "boron_cage"))

    def test_bridge_needs_source_and_matching_geometry(self):
        atoms = [
            ["B", "0", "0", "0"],
            ["H", "1.25", "0", "0"],
            ["Fe", "2.95", "0", "0"],
        ]
        source = {"smiles_csd_api": "[B][H][Fe]"}
        self.assertEqual(
            screen(_row(), atoms, source)[:2], ("excluded", "boron_hydrogen_bridge")
        )
        self.assertIsNone(screen(_row(), atoms, None))
        atoms[1][1] = "0.1"
        self.assertEqual(
            screen(_row(), atoms, source)[:2], ("pending", "boron_bridge_review")
        )
