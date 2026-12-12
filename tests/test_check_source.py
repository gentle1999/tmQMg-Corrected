"""Audit synthetic CSD-to-SDF mappings without calling the assignment code."""

import json
import sys
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
with patch.object(sys, "path", [str(ROOT), *sys.path]):
    from scripts.check_source import audit_graph


def checked(raw, target, limits, assignment=None):
    mol = Chem.MolFromSmiles(target, sanitize=False)
    if "paired_carbenes" in limits:
        mol.SetProp(
            "PAIRED_CARBENES",
            json.dumps(limits["paired_carbenes"], separators=(",", ":")),
        )
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    formula = " ".join(f"{s}{n}" for s, n in Counter(symbols).items())
    row = {
        "id": "TEST",
        "charge": 0,
        "multiplicity": 1,
        "csd_input": {"formula": formula},
        "constraints": {"unresolved": [], **limits},
        "graph_source": "CSD smiles_csd_api" if raw else "XYZ + g-xTB WBO",
        "wbo_analysis": {"cohort": None},
        "gxtb": [],
    }
    if assignment is not None:
        row["assignment"] = assignment
    counts: Counter[str] = Counter()
    audit_graph(row, symbols, raw, mol, counts)
    return counts


RAW = "N#[Re]=O"
TARGET = "[O-2]->[Re+5]<-[N-3]"
LIMITS = {
    "metal": 2,
    "source_to_xyz": [3, 2, 1],
    "charges": [-2, 5, -3],
    "valences": [0, 0, 0],
    "donors": [1, 3],
    "metal_multiples": [[1, 2], [3, 3]],
}
ASSIGNMENT = {
    "reason": "atom_mapping",
    "detail": {},
    "mapping": "relaxed",
    "formula_conflict": False,
    "donors": [1, 3],
    "charges": [[1, 0, -2], [2, 0, 5], [3, 0, -3]],
    "edits": [],
    "hydrogens": [],
    "bracket_h": [],
    "unmeasured": [[1, 2], [2, 3]],
}


class CheckSourceTests(unittest.TestCase):
    def test_direct_multiple_orders_are_mapped_to_xyz(self):
        counts = checked(RAW, TARGET, LIMITS)
        self.assertEqual(counts["double_to_dative"], 1)
        self.assertEqual(counts["triple_to_dative"], 1)
        self.assertEqual(counts["single_to_dative"], 0)
        for entries in (
            None,
            [[1, 2]],
            [[3, 3], [1, 2]],
            [[1, 2], [1, 2], [3, 3]],
            [[1, 2], [2, 3], [3, 3]],
            [[True, 2], [3, 3]],
            [[1, 2.0], [3, 3]],
            [[1, 3], [3, 2]],
        ):
            with self.subTest(entries=entries), self.assertRaises(ValueError):
                checked(RAW, TARGET, LIMITS | {"metal_multiples": entries})
        limits = LIMITS.copy()
        del limits["metal_multiples"]
        with self.assertRaisesRegex(ValueError, "metal_multiples"):
            checked(RAW, TARGET, limits)

    def test_direct_contact_requires_correct_direction_and_detached_charge(self):
        with self.assertRaisesRegex(ValueError, "invalid metal contact"):
            checked(RAW, "[O-2]<-[Re+5]<-[N-3]", LIMITS)
        with self.assertRaisesRegex(ValueError, "invalid multiple-bond donor"):
            checked(RAW, "[O-]->[Re+4]<-[N-3]", LIMITS | {"charges": [-1, 4, -3]})
        with self.assertRaisesRegex(ValueError, "unconverted"):
            checked(
                RAW,
                "O=[Re]#N",
                LIMITS
                | {
                    "charges": [0, 0, 0],
                    "valences": [2, 5, 3],
                    "donors": [],
                    "metal_multiples": [],
                },
            )

    def test_boron_with_one_ligand_bond(self):
        limits = {
            "metal": 3,
            "source_to_xyz": [1, 2, 3],
            "charges": [0, 0, 0],
            "valences": [1, 3, 2],
            "donors": [],
            "metal_multiples": [],
        }
        counts = checked("[H]B=[Cr]", "[H]B=[Cr]", limits)
        self.assertEqual(counts["M="], 1)
        with self.assertRaisesRegex(ValueError, "invalid multiple-bond donor"):
            checked(
                "[H]B=[Cr]",
                "[H][B-4]->[Cr+4]",
                limits
                | {
                    "charges": [0, -4, 4],
                    "valences": [1, 1, 0],
                    "donors": [2],
                    "metal_multiples": [[2, 2]],
                },
            )

    def test_alkylidene_cannot_be_replaced_by_a_dianionic_donor(self):
        limits = {
            "metal": 1,
            "source_to_xyz": [1, 2, 3, 4],
            "charges": [0, 0, 0, 0],
            "valences": [2, 4, 1, 1],
            "donors": [],
            "metal_multiples": [],
        }
        raw = "[W]=C([H])[H]"
        with self.assertRaisesRegex(ValueError, "paired carbene"):
            checked(raw, raw, limits)
        limits["paired_carbenes"] = [2]
        self.assertEqual(checked(raw, raw, limits)["M="], 1)
        for source, converted in [(raw, [[2, 2]]), ("[W]C([H])[H]", [])]:
            with (
                self.subTest(source=source),
                self.assertRaisesRegex(ValueError, "expected neutral M=C"),
            ):
                checked(
                    source,
                    "[W+2]<-[C-2]([H])[H]",
                    limits
                    | {
                        "charges": [2, -2, 0, 0],
                        "valences": [0, 2, 1, 1],
                        "donors": [2],
                        "metal_multiples": converted,
                    },
                )

    def test_low_valence_carbon_cannot_keep_a_metal_single(self):
        for target, charges, valences, error in (
            ("[Re+2][C-2][H]", [2, -2, 0], [1, 2, 1], "invalid C2 donor state"),
            ("[Re+][C-]([H])[H]", [1, -1, 0, 0], [1, 3, 1, 1], "expected neutral M=C"),
        ):
            limits = {
                "metal": 1,
                "source_to_xyz": list(range(1, len(charges) + 1)),
                "charges": charges,
                "valences": valences,
                "donors": [],
                "metal_multiples": [],
            }
            with (
                self.subTest(target=target),
                self.assertRaisesRegex(ValueError, error),
            ):
                checked(target, target, limits)

    def test_inferred_edits_only_exempt_matching_preconversion_orders(self):
        counts = checked(RAW, TARGET, LIMITS, ASSIGNMENT)
        self.assertEqual(counts["assigned_double_to_dative"], 1)
        self.assertEqual(counts["assigned_triple_to_dative"], 1)
        self.assertEqual(counts["assigned_edits"], 0)
        for raw, multiples, edits in (
            ("N#[Re]O", [[1, 2], [3, 3]], [[1, 2, 1, 9]]),
            ("N#[Re]O", [[3, 3]], []),
            (RAW, [[3, 3]], [[1, 2, 2, 9]]),
            (RAW, [[1, 2], [3, 2]], [[2, 3, 3, 9]]),
        ):
            with self.subTest(raw=raw, multiples=multiples):
                limits = LIMITS | {"metal_multiples": multiples}
                counts = checked(raw, TARGET, limits, ASSIGNMENT | {"edits": edits})
                self.assertEqual(counts["assigned_edits"], len(edits))
                if edits:
                    with self.assertRaisesRegex(ValueError, "assigned edits"):
                        checked(raw, TARGET, limits, ASSIGNMENT)

    def test_no_source_means_all_contacts_are_edits(self):
        limits = LIMITS | {"source_to_xyz": []}
        info = ASSIGNMENT | {"mapping": "none", "edits": [[1, 2, 0, 9], [2, 3, 0, 9]]}
        counts = checked("", TARGET, limits, info)
        self.assertEqual(counts["assigned_edits"], 2)

    def test_terminal_hydrogen_is_a_neutral_single_even_when_expanded(self):
        limits = {
            "metal": 1,
            "source_to_xyz": [1],
            "charges": [0, 0],
            "valences": [1, 1],
            "donors": [],
            "metal_multiples": [],
        }
        for raw, positions in (("[FeH]", [1]), ("[Fe][H]", [1, 2])):
            counts = checked(raw, "[Fe][H]", limits | {"source_to_xyz": positions})
            self.assertEqual(counts["terminal_H_singles"], 1)
        with self.assertRaisesRegex(ValueError, "neutral terminal"):
            checked(
                "[FeH]",
                "[Fe+]<-[H-]",
                limits | {"charges": [1, -1], "donors": [2], "valences": [0, 0]},
            )

    def test_shared_hydrogen_donates_and_keeps_its_covalent_parent(self):
        limits = {
            "metal": 1,
            "source_to_xyz": [1, 2, 3],
            "charges": [0, 0, 0],
            "valences": [0, 1, 1],
            "donors": [2, 3],
            "metal_multiples": [],
        }
        raw = "[Fe]1[H][H]1"
        counts = checked(raw, "[Fe]1<-[H][H]->1", limits)
        self.assertEqual(counts["shared_H_donors"], 2)
        self.assertEqual(counts["single_to_dative"], 2)
        with self.assertRaisesRegex(ValueError, "shared H donor"):
            checked(raw, raw, limits | {"donors": [], "valences": [2, 2, 2]})
