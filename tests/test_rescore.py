"""Exercise carbene projection only when the optional comparator is installed."""

import csv
import io
import subprocess
import sys
import unittest
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import patch

from rdkit import Chem

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if find_spec("molgr"):
    with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
        from rescore import equivalence_reference


def reference():
    mol = Chem.AddHs(Chem.MolFromSmiles("[W]=[CH2]"))
    mol.SetProp("CASE_ID", "TEST")
    mol.SetProp("INPUT_MULTIPLICITY", "1")
    mol.SetProp("PAIRED_CARBENES", "[2]")
    return mol


@unittest.skipUnless(find_spec("molgr"), "requires the scoring extra")
class ScoringTests(unittest.TestCase):
    def test_project_only_the_declared_carbon_on_a_copy(self):
        mol = reference()
        original = mol.ToBinary(Chem.PropertyPickleOptions.AllProps)
        ref = equivalence_reference(mol)
        self.assertEqual(mol.ToBinary(Chem.PropertyPickleOptions.AllProps), original)
        for atom in ref.GetAtoms():
            count = "MOLGR_UNPAIRED_ELECTRON_COUNT"
            unknown = "MOLGR_UNRESOLVED_TWO_ELECTRON_CENTER"
            if atom.GetIdx() == 1:
                self.assertEqual(atom.GetIntProp(count), 0)
                self.assertFalse(atom.GetBoolProp(unknown))
            else:
                self.assertFalse(atom.HasProp(count) or atom.HasProp(unknown))

    def test_reject_incomplete_pairing_or_radicals(self):
        for sites in (None, "[1]", "[2,2]", "[true]"):
            mol = reference()
            if sites is None:
                mol.ClearProp("PAIRED_CARBENES")
            else:
                mol.SetProp("PAIRED_CARBENES", sites)
            with (
                self.subTest(sites=sites),
                self.assertRaisesRegex(ValueError, "PAIRED_CARBENES"),
            ):
                equivalence_reference(mol)
        mol = reference()
        mol.GetAtomWithIdx(1).SetNumRadicalElectrons(2)
        with self.assertRaisesRegex(ValueError, "invalid M=C"):
            equivalence_reference(mol)

    def test_multiprocessing_preserves_pairs_and_upstream_disagreements(self):
        output = subprocess.check_output(
            [
                sys.executable,
                str(SCRIPTS / "rescore.py"),
                "--jobs",
                "2",
                "AGUXIK",
                "CEZPAC",
                "FACFIA",
            ],
            text=True,
        )
        decisions = {
            r["id"]: r["recomputed"] for r in csv.DictReader(io.StringIO(output))
        }
        self.assertEqual(
            decisions,
            {"AGUXIK": "Equivalent", "CEZPAC": "Equivalent", "FACFIA": "Inconclusive"},
        )
