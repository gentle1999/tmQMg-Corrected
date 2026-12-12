"""Exercise inferred Lewis assignments and their one-based XYZ audit records."""

import math
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    from infer import complete


def source(smiles, formula):
    return {"smiles_csd_api": smiles, "formula_heaviest_fragment": formula}


def pentagon(symbols, radius, start=0):
    atoms = []
    for i, symbol in enumerate(symbols, start):
        angle = i * 2 * math.pi / 5
        atoms.append([symbol, radius * math.cos(angle), radius * math.sin(angle), 0])
    return atoms


class InferenceTests(unittest.TestCase):
    def test_nickel_chloride_without_csd_lists_every_inferred_edge(self):
        atoms = [["Ni", 0, 0, 0], ["Cl", 2.2, 0, 0], ["Cl", -2.2, 0, 0]]
        values = {(1, 2): 0.9, (1, 3): 1.1}
        for label in (None, "", "API_smiles_missing", "not_in_database"):
            with self.subTest(label=label):
                src = None if label is None else source(label, "Cl2 Ni1")
                orders, limits, report, audit = complete(
                    atoms, src, 0, values, "missing_source", {}
                )
                self.assertEqual(orders, {})
                self.assertEqual(limits["source_to_xyz"], [])
                self.assertEqual(limits["charges"], [2, -1, -1])
                self.assertEqual(limits["donors"], [2, 3])
                self.assertEqual(audit["mapping"], "none")
                self.assertEqual(audit["edits"], [[1, 2, 0, 9], [1, 3, 0, 9]])
                self.assertEqual(audit["fit"]["observed"], 2)
                self.assertAlmostEqual(audit["fit"]["squared_error"], 0.02)
                self.assertEqual(report["observed"], 0)

    def test_metal_wbo_cannot_turn_unassigned_halide_into_a_double(self):
        atoms = [["Ru", 0, 0, 0], ["Cl", 2.2, 0, 0], ["Br", -2.4, 0, 0]]
        _, limits, _, _ = complete(
            atoms, None, 0, {(1, 2): 1.9, (1, 3): 1.8}, "missing_source", {}
        )
        self.assertEqual(limits["charges"], [2, -1, -1])
        self.assertEqual(limits["donors"], [2, 3])

    def test_ionic_donors_track_source_multiple_orders_separately_from_edits(self):
        atoms = [
            ["Re", 0, 0, 0],
            ["N", 1.65, 0, 0],
            ["O", -1.7, 0, 0],
            ["Cl", 0, 2.25, 0],
            ["N", 0, -2.05, 0],
            ["H", 0.90, -2.50, 0],
            ["H", -0.45, -2.50, 0.78],
            ["H", -0.45, -2.50, -0.78],
        ]
        src = source("N#[Re](=O)(Cl)[NH3]", "Cl1 H3 N2 O1 Re1")
        # The metal WBOs favor different orders, but the CSD orders are feasible.
        values = {(1, 2): 0.6, (1, 3): 1.0, (1, 4): 2.4, (1, 5): 0.32}
        orders, limits, _, audit = complete(atoms, src, 0, values, "valence_check", {})
        self.assertEqual(
            orders,
            {(5, 6): 1, (5, 7): 1, (5, 8): 1},
        )
        self.assertEqual(limits["source_to_xyz"], [2, 1, 3, 4, 5])
        self.assertEqual(limits["valences"], [0, 0, 0, 0, 3, 1, 1, 1])
        self.assertEqual(limits["charges"], [6, -3, -2, -1, 0, 0, 0, 0])
        self.assertEqual(limits["metal_multiples"], [[2, 3], [3, 2]])
        self.assertEqual(limits["donors"], [2, 3, 4, 5])
        self.assertEqual(audit["donors"], limits["donors"])
        self.assertEqual(audit["edits"], [])
        self.assertEqual(audit["hydrogens"], [[6, 5], [7, 5], [8, 5]])
        self.assertEqual(audit["unmeasured"], [[5, 6], [5, 7], [5, 8]])

    def test_only_impossible_fluorine_double_bond_is_changed(self):
        atoms = [["Re", 0, 0, 0], ["F", 1.84, 0, 0], ["Cl", -2.2, 0, 0]]
        src = source("F=[Re]Cl", "Cl1 F1 Re1")
        detail = {"element": "F", "xyz_atom": 2, "valence": 2}
        orders, limits, _, audit = complete(
            atoms, src, 0, {(1, 2): 1.8, (1, 3): 2.7}, "valence_check", detail
        )
        self.assertEqual(orders, {})
        self.assertEqual(limits["donors"], [2, 3])
        self.assertEqual(limits["charges"], [2, -1, -1])
        self.assertEqual(audit["mapping"], "standard")
        self.assertEqual(audit["reason"], "valence_check")
        self.assertEqual(audit["detail"], detail)
        self.assertEqual(audit["edits"], [[1, 2, 2, 9]])
        self.assertFalse(audit["expanded"])

    def test_stretched_contact_requires_independent_support(self):
        atoms = [["Ni", 0, 0, 0], ["F", 1.8, 0, 0], ["Br", -5, 0, 0]]
        src = source("F[Ni]Br", "Br1 F1 Ni1")
        values = {(1, 2): 0.89}
        orders, limits, _, audit = complete(atoms, src, 0, values, "atom_mapping", {})
        self.assertEqual(audit["mapping"], "relaxed")
        self.assertEqual(audit["stretched"], [[1, 3, 5.0]])
        self.assertEqual(audit["edits"], [[1, 3, 1, 0]])
        self.assertEqual(audit["charges"], [[1, 0, 2], [2, 0, -1], [3, 0, -1]])
        self.assertEqual(limits["charges"], [2, -1, -1])
        self.assertEqual(limits["donors"], [2])
        self.assertEqual(orders, {})
        self.assertEqual(audit["fragments"], 2)

        orders, limits, _, audit = complete(
            atoms, src, 0, values | {(1, 3): 0.27}, "atom_mapping", {}
        )
        self.assertEqual(orders, {})
        self.assertEqual(limits["donors"], [2, 3])
        self.assertEqual(audit["edits"], [])
        self.assertEqual(audit["stretched"], [])
        self.assertEqual(audit["fragments"], 1)

    def test_dihydrogen_stays_neutral_while_fluoride_donates(self):
        atoms = [
            ["Ru", 0, 0, 0],
            ["H", 1.6, 0.38, 0],
            ["H", 1.6, -0.38, 0],
            ["F", -1.9, 0, 0],
        ]
        src = source("[H]1[Ru]([H]1)F", "F1 H2 Ru1")
        values = {(1, 2): 0.26, (1, 3): 0.24, (2, 3): 0.7, (1, 4): 0.91}
        orders, limits, _, audit = complete(
            atoms, src, 0, values, "hydrogen_mapping", {}
        )
        self.assertEqual(orders, {(2, 3): 1})
        self.assertEqual(limits["donors"], [2, 3, 4])
        self.assertEqual(limits["charges"], [1, 0, 0, -1])
        self.assertEqual(limits["valences"], [0, 1, 1, 0])
        self.assertEqual(audit["hydrogens"], [[2, 3], [3, 2]])
        self.assertEqual(audit["edits"], [])
        self.assertEqual(audit["fit"]["observed"], 4)

    def test_missing_ring_wbo_is_inferred_but_excluded_from_fit(self):
        atoms = []
        for symbol, radius, start in (("C", 1.4, 0), ("H", 2.5, 1)):
            for i in range(start, 6):
                angle = i * math.pi / 3
                atoms.append(
                    [symbol, radius * math.cos(angle), radius * math.sin(angle), 0]
                )
        atoms.append(["Cu", 3.4, 0, 0])
        src = source("c1ccccc1[Cu]", "C6 Cu1 H5")
        values = {(i, i + 1): 1.9 if i % 2 else 1.1 for i in range(1, 6)}
        values.update({(i, i + 5): 1.0 for i in range(2, 7)})
        values[1, 12] = 1.0
        orders, limits, report, audit = complete(
            atoms, src, 0, values, "missing_aromatic_wbo", {"edges": [[1, 6]]}
        )
        self.assertEqual(orders[1, 6], 1)
        self.assertEqual(limits["unresolved"], [[i, i + 1] for i in range(1, 6)])
        self.assertEqual(audit["unmeasured"], [[1, 6]])
        self.assertEqual(audit["edits"], [])
        self.assertEqual(report["observed"], 5)
        self.assertAlmostEqual(report["squared_error"], 0.05)
        self.assertEqual(audit["fit"]["observed"], 11)

    def test_carbonyl_corrects_inverted_charges_without_charging_metal(self):
        atoms = [["Cr", 0, 0, 0], ["C", 1.9, 0, 0], ["O", 3.05, 0, 0]]
        src = source("[Cr][C+]#[O-]", "C1 Cr1 O1")
        orders, limits, _, audit = complete(
            atoms, src, 0, {(1, 2): 1.1, (2, 3): 2.16}, "valence_check", {}
        )
        self.assertEqual(orders, {(2, 3): 3})
        self.assertEqual(limits["donors"], [2])
        self.assertEqual(limits["charges"], [0, -1, 1])
        self.assertEqual(audit["charges"], [[2, 1, -1], [3, -1, 1]])
        self.assertEqual(audit["edits"], [])

    def test_carbonyl_and_isocyanide_donate_through_carbon_without_csd(self):
        atoms = [
            ["Ni", 0, 0, 0],
            ["C", 1.85, 0, 0],
            ["O", 3.01, 0, 0],
            ["C", -1.85, 0, 0],
            ["N", -3.04, 0, 0],
            ["C", -4.48, 0, 0],
            ["H", -4.85, 1, 0],
            ["H", -4.85, -0.5, 0.86],
            ["H", -4.85, -0.5, -0.86],
        ]
        values = {(1, 2): 0.96, (2, 3): 2.14, (1, 4): 0.8, (4, 5): 2.4, (5, 6): 1.0}
        orders, limits, _, _ = complete(atoms, None, 0, values, "missing_source", {})
        self.assertEqual(limits["donors"], [2, 4])
        self.assertEqual(limits["charges"], [0, -1, 1, -1, 1, 0, 0, 0, 0])
        self.assertEqual(
            orders, {(2, 3): 3, (4, 5): 3, (5, 6): 1, (6, 7): 1, (6, 8): 1, (6, 9): 1}
        )

    def test_cyclopentadienyl_ring_retains_two_double_bonds_and_one_anion(self):
        atoms = [["Fe", 0, 0, 1.7], *pentagon("CCCCC", 1.2), *pentagon("HHHHH", 2.28)]
        src = source("[Fe]1234c5c1c2c3c45", "C5 Fe1 H5")
        ring = {(2, 3): 1.8, (3, 4): 1.2, (4, 5): 1.8, (5, 6): 1.2, (2, 6): 1.2}
        values = ring | {(1, i): 0.4 for i in range(2, 7)}
        orders, limits, _, audit = complete(
            atoms, src, 0, values, "aromatic_valence", {}
        )
        self.assertEqual(limits["donors"], [2, 3, 4, 5, 6])
        self.assertEqual(limits["charges"], [1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0])
        self.assertEqual({e for e in ring if orders[e] == 2}, {(2, 3), (4, 5)})
        self.assertEqual(audit["edits"], [])

    def test_weak_contacts_of_a_pi_ring_are_kept_together_without_csd(self):
        atoms = [["Y", 0, 0, 2.38], *pentagon("CCCCC", 1.2), *pentagon("HHHHH", 2.28)]
        ring = {(2, 3): 1.45, (3, 4): 1.30, (4, 5): 1.45, (5, 6): 1.30, (2, 6): 1.30}
        values = ring | {(1, i): 0.15 for i in range(2, 7)}
        orders, limits, _, audit = complete(
            atoms, None, 0, values, "missing_source", {}
        )
        self.assertEqual(limits["donors"], [2, 3, 4, 5, 6])
        self.assertEqual({e for e in ring if orders[e] == 2}, {(2, 3), (4, 5)})
        self.assertEqual(limits["charges"][:6], [1, 0, 0, 0, 0, -1])
        self.assertEqual(audit["fragments"], 1)

    def test_allyl_pi_coordination_includes_the_weak_central_contact(self):
        atoms = [
            ["Pd", 0, 0, 1.75],
            ["C", -1.2, -0.35, 0],
            ["C", 0, 0.35, 0],
            ["C", 1.2, -0.35, 0],
            ["H", -2.14, 0.2, 0],
            ["H", -1.2, -1.43, 0],
            ["H", 0, 1.43, 0],
            ["H", 2.14, 0.2, 0],
            ["H", 1.2, -1.43, 0],
        ]
        values = {(1, 2): 0.49, (1, 3): 0.144, (1, 4): 0.38, (2, 3): 1.33, (3, 4): 1.47}
        orders, limits, _, _ = complete(atoms, None, 0, values, "missing_source", {})
        self.assertEqual(limits["donors"], [2, 3, 4])
        self.assertEqual(limits["charges"][:4], [1, -1, 0, 0])
        self.assertEqual((orders[2, 3], orders[3, 4]), (1, 2))

    def test_alkylidene_without_a_source_counts_the_metal_double_in_the_fit(self):
        atoms = [
            ["W", 0, 0, 0],
            ["C", 1.8, 0, 0],
            ["H", 2.34, 0.94, 0],
            ["H", 2.34, -0.94, 0],
        ]
        values = {(1, 2): 1.8, (2, 3): 1.0, (2, 4): 1.0}
        orders, limits, _, audit = complete(
            atoms, None, 0, values, "missing_source", {}
        )
        self.assertEqual(orders, {(1, 2): 2, (2, 3): 1, (2, 4): 1})
        self.assertEqual(limits["charges"], [0, 0, 0, 0])
        self.assertEqual(limits["metal_multiples"], [])
        self.assertEqual(audit["donors"], [])
        self.assertEqual(audit["edits"], [[1, 2, 0, 2], [2, 3, 0, 1], [2, 4, 0, 1]])
        self.assertEqual(
            audit["detail"]["ligand_states"],
            [{"kind": "metal_carbon_double", "atoms": [1, 2]}],
        )
        self.assertAlmostEqual(audit["fit"]["squared_error"], 0.04)

    def test_carbene_donation_records_the_internal_resonance_edit(self):
        atoms = [
            ["Ni", 3.05, 0, 0],
            *pentagon("CNCCN", 1.17),
            *pentagon("HHHH", 2.2, 1),
        ]
        values = {(1, 2): 0.65, (2, 3): 1.58, (2, 6): 1.23, (4, 5): 1.8}
        for bond, multiples in [("", []), ("=", [[2, 2]])]:
            src = source(f"[Ni]{bond}[C]1NC=CN1", "C3 H4 N2 Ni1")
            orders, limits, _, audit = complete(
                atoms, src, 0, values, "carbene_resonance", {}
            )
            self.assertEqual(limits["donors"], [2])
            self.assertEqual(limits["metal_multiples"], multiples)
            self.assertEqual(limits["charges"][:6], [0, -1, 1, 0, 0, 0])
            self.assertEqual((orders[2, 3], orders[2, 6], orders[4, 5]), (2, 1, 2))
            self.assertEqual(audit["edits"], [[2, 3, 1, 2]])

    def test_multiple_bond_tie_keeps_metal_double(self):
        atoms = [
            ["Ti", 0, 0, 0],
            ["O", 1.83, 0, 0],
            ["Si", 3.51, 0, 0],
            ["F", 5.1, 0, 0],
            ["F", 3.51, 1.6, 0],
            ["F", 3.51, -1.6, 0],
        ]
        src = source("[Ti]=O=[Si](F)(F)F", "F3 O1 Si1 Ti1")
        orders, limits, _, audit = complete(
            atoms, src, 0, {(1, 2): 0.87, (2, 3): 1.01}, "valence_check", {}
        )
        self.assertNotIn((1, 2), orders)
        self.assertEqual(limits["metal_multiples"], [[2, 2]])
        self.assertEqual(limits["donors"], [2])
        self.assertEqual(limits["charges"][1], -1)
        self.assertEqual(audit["edits"], [[2, 3, 2, 1]])

    def test_stretched_contact_replaced_by_observed_ligand_bond(self):
        atoms = [["Ni", 0, 0, 0], ["F", 2.05, 0, 0], ["Cl", 3.7, 0, 0]]
        src = source("Cl[Ni]F", "Cl1 F1 Ni1")
        orders, limits, _, audit = complete(
            atoms, src, 0, {(1, 2): 0.4, (2, 3): 0.8}, "atom_mapping", {}
        )
        self.assertEqual(orders, {(2, 3): 1})
        self.assertEqual(limits["donors"], [2])
        self.assertEqual(audit["edits"], [[1, 3, 1, 0], [2, 3, 0, 1]])
        self.assertEqual(audit["fragments"], 1)
