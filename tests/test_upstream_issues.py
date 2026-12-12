"""Regression checks for the direct upstream annotation audit."""

import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from rdkit import Chem

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    from upstream_issues import analyze_part, hydrogen_sites


class UpstreamIssues(unittest.TestCase):
    def test_independent_of_equivalence_and_metal_charge(self):
        # Both examples are neutral with an even electron count. Only the
        # second has a change in ligand bond order and ligand charge.
        pairs = (
            ("A", "[Ag+].[Cl-]", "[Ag].[Cl]", ["Ag", "Cl"]),
            ("B", "[Ni].[S]=[C]", "[Ni+2].[S-][C-]", ["Ni", "S", "C"]),
        )
        with TemporaryDirectory() as directory:
            root = Path(directory)
            part = {k: root / k for k in ("metadata", "xyz", "sdf")}
            with (
                part["metadata"].open("w") as metadata,
                part["xyz"].open("w") as xyz,
                Chem.SDWriter(str(part["sdf"])) as sdf,
            ):
                for case, upstream, selected, elements in pairs:
                    row = {
                        "id": case,
                        "benchmark": True,
                        "charge": 0,
                        "multiplicity": 1,
                        "original_smiles": upstream,
                        "status": "retained",
                    }
                    print(json.dumps(row), file=metadata)
                    print(len(elements), file=xyz)
                    print(f"id={case} charge=0 multiplicity=1", file=xyz)
                    for i, element in enumerate(elements):
                        print(element, i, 0, 0, file=xyz)
                    mol = Chem.MolFromSmiles(selected)
                    mol.SetProp("CASE_ID", case)
                    sdf.write(mol)
            counts, issues, edits, metals = analyze_part(part)
        self.assertEqual(counts["pairs"], 2)
        self.assertEqual([r["id"] for r in issues], ["B"])
        self.assertTrue(issues[0]["bond_order"])
        self.assertEqual([r["id"] for r in edits], ["B"])
        self.assertEqual([row[-1] for row in metals], [-1, 2])

    def test_hydrogen_locations_are_independent_of_atom_order(self):
        left = hydrogen_sites("[CH3][CH2][OH]")
        self.assertEqual(left, hydrogen_sites("[OH][CH2][CH3]"))
        self.assertNotEqual(left, hydrogen_sites("[CH3][CH][OH2]"))
