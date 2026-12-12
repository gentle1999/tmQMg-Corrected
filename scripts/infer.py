"""Choose one charge-balanced Lewis structure when direct CSD transcription fails."""

import math
import warnings
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
from rdkit import Chem
from scipy.optimize import (  # type: ignore[import-untyped]
    Bounds,
    LinearConstraint,
    milp,
)
from scipy.sparse import csc_matrix  # type: ignore[import-untyped]

from atom_mapping import Pending, map_atoms, map_atoms_relaxed
from coordination import DONORS, coordinate, pair, paired_carbenes
from dataset import TM, explicit_h_parser
from ligand_states import resolve
from structure import form_graph, inventory
from wbo import assign

XYZ_SOURCE = "XYZ + g-xTB WBO"
TABLE = Chem.GetPeriodicTable()
# (covalent valence, formal charge) for a ligand atom. The metal is balanced
# separately. Directed contacts do not contribute to either covalent sum.
STATES = {
    "H": ((1, 0), (0, -1)),
    "B": ((3, 0), (4, -1), (2, 1)),
    "C": ((4, 0), (3, -1), (3, 1)),
    "Si": ((4, 0), (3, -1), (5, -1), (6, -2)),
    "N": ((3, 0), (4, 1), (2, -1), (1, -2)),
    "O": ((2, 0), (1, -1), (3, 1), (0, -2)),
    "F": ((1, 0), (0, -1)),
}
for el in ("P", "As"):
    STATES[el] = ((3, 0), (5, 0), (4, 1), (2, -1), (6, -1))
for el in ("S", "Se"):
    STATES[el] = (
        (2, 0),
        (4, 0),
        (6, 0),
        (1, -1),
        (3, 1),
        (5, 1),
        (0, -2),
        (5, -1),
        (3, -1),
    )
for el in ("Cl", "Br", "I"):
    STATES[el] = ((1, 0), (0, -1), (2, 1), (3, 2), (4, 3))
# Hexacoordinate I+ keeps all six I–O bonds of a periodate ion.
STATES["I"] += ((3, 0), (5, 0), (6, 1))
MISSING = {"", "not_in_database", "API_smiles_missing"}


class Problem:
    """Sparse binary choices for edges and sites, with exact integer balances."""

    def __init__(self):
        self.c = []
        self.rows: defaultdict[object, dict[int, int]] = defaultdict(dict)
        self.limits = {}

    def var(self, cost, terms):
        k = len(self.c)
        self.c.append(cost)
        for key, val in terms.items():
            if val:
                self.rows[key][k] = val
        return k

    def bound(self, key, lower, upper):
        self.limits[key] = (lower, upper)

    def solve(self):
        ri = []
        ci = []
        weights = []
        for i, key in enumerate(self.limits):
            for j, v in self.rows[key].items():
                ri.append(i)
                ci.append(j)
                weights.append(v)
        matrix = csc_matrix((weights, (ri, ci)), shape=(len(self.limits), len(self.c)))
        lo, hi = zip(*self.limits.values(), strict=True)
        with warnings.catch_warnings():
            # SciPy passes this HiGHS option through. Workers run in independent processes.
            warnings.filterwarnings("ignore", message="Unrecognized options detected.*")
            answer = milp(
                self.c,
                integrality=1,
                bounds=Bounds(0, 1),
                constraints=LinearConstraint(matrix, lo, hi),  # pyright: ignore[reportArgumentType]
                options={"threads": 1, "mip_rel_gap": 0.0},
            )
        if answer.status == 2:
            return None
        if not answer.success:
            raise RuntimeError(answer.message)
        return np.rint(answer.x).astype(int)


def inputs(atoms, raw):
    symbols = [a[0] for a in atoms]
    (metal,) = [i for i, s in enumerate(symbols, 1) if TABLE.GetAtomicNumber(s) in TM]
    coords = [tuple(map(float, a[1:])) for a in atoms]
    positions = []
    base = [0] * len(atoms)
    bracket = {}
    reference = {}
    if raw and raw not in MISSING:
        mol = Chem.MolFromSmiles(raw, explicit_h_parser(sanitize=False))
        if mol is None:
            raise ValueError("Unexpected unreadable API record")
        mol.UpdatePropertyCache(strict=False)
        try:
            mapping, hydrogen = map_atoms(mol, atoms)
            mode = "standard"
        except Pending:
            mapping, hydrogen = map_atoms_relaxed(mol, atoms)
            mode = "relaxed"
        positions = [mapping[i] for i in range(mol.GetNumAtoms())]
        for a in mol.GetAtoms():
            i = mapping[a.GetIdx()]
            base[i - 1] = a.GetFormalCharge()
            if a.GetNumExplicitHs():
                bracket[i] = a.GetNumExplicitHs()
        for b in mol.GetBonds():
            edge = pair(mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()])
            reference[edge] = 1.5 if b.GetIsAromatic() else int(b.GetBondTypeAsDouble())
    else:
        mode = "none"
        heavy = [i for i, s in enumerate(symbols, 1) if s != "H"]
        hydrogen = {
            i: min(heavy, key=lambda j: math.dist(coords[i - 1], coords[j - 1]))
            for i, s in enumerate(symbols, 1)
            if s == "H"
        }
    return symbols, metal, coords, positions, base, bracket, reference, hydrogen, mode


def contacts(symbols, metal, coords, values, reference, hydrogen, positions, expand):
    """Candidate connectivity, with CSD precedence and explicit terminal H."""
    radii = [TABLE.GetRcovalent(s) for s in symbols]

    def ratio(i, j):
        return math.dist(coords[i - 1], coords[j - 1]) / (radii[i - 1] + radii[j - 1])

    edges = set(reference)
    for h, j in hydrogen.items():
        if h not in positions:
            edges.add(pair(h, j))
    if reference:
        # A stretched source edge may describe a different connectivity in
        # the optimized geometry. Look for a replacement at the affected sites.
        edges = {e for e in edges if ratio(*e) <= 1.55 or values.get(e, 0) >= 0.1}
        lost = reference.keys() - edges
        if lost:
            broken = {i for e in lost for i in e}
            # A ring can move off the metal and form a new C–C bond to
            # another ligand. Its last nominal M–C link would otherwise
            # hide that replacement by keeping the fragments connected.
            detached = {i for e in lost if metal in e for i in e if i != metal}
            for c, symbol in enumerate(symbols, 1):
                edge = pair(c, metal)
                if (
                    symbol != "C"
                    or reference.get(edge) != 1
                    or edge not in edges
                    or edge in values
                    or ratio(*edge) <= 1.27
                    or sum(pair(c, i) in reference for i in detached) < 2
                ):
                    continue
                if any(
                    other == "C"
                    and pair(metal, j) in edges
                    and pair(c, j) not in reference
                    and values.get(pair(c, j), 0) >= 0.65
                    and ratio(c, j) <= 1.30
                    for j, other in enumerate(symbols, 1)
                ):
                    edges.remove(edge)
                    broken.add(c)
            groups = {i: {i} for i in range(1, len(symbols) + 1)}
            for i, j in edges:
                merged = groups[i] | groups[j]
                for k in merged:
                    groups[k] = merged
            for (i, j), w in sorted(values.items(), key=lambda item: -item[1]):
                if (i, j) in edges or w < 0.65 or ratio(i, j) > 1.30:
                    continue
                if i not in broken and j not in broken and j in groups[i]:
                    continue
                h = next((k for k in (i, j) if symbols[k - 1] == "H"), None)
                if h is not None:
                    if h not in broken or any(h in e and e in values for e in edges):
                        continue
                    edges = {e for e in edges if h not in e}
                edges.add((i, j))
            # If a replacement C–C bond involves a formerly terminal CO,
            # check the O end of the new acyl group for side-on binding.
            for (i, j), order in reference.items():
                if order != 3 or {symbols[i - 1], symbols[j - 1]} != {"C", "O"}:
                    continue
                c, o = (i, j) if symbols[i - 1] == "C" else (j, i)
                if (
                    reference.get(pair(c, metal)) == 1
                    and ratio(metal, o) <= 1.27
                    and values.get(pair(metal, o), 0) >= 0.10
                    and any(
                        symbols[k - 1] == "C"
                        and pair(c, k) in edges
                        and pair(c, k) not in reference
                        for k in broken
                    )
                ):
                    edges.add(pair(metal, o))
        if expand:
            edges.update(
                (i, j)
                for (i, j), w in values.items()
                if w >= 0.65
                and ratio(i, j) <= 1.30
                and "H" not in (symbols[i - 1], symbols[j - 1])
            )
        return edges
    heavy = [i for i, s in enumerate(symbols, 1) if s != "H"]
    for i, j in combinations(heavy, 2):
        w = values.get((i, j), 0)
        d = ratio(i, j)
        if metal in (i, j):
            if (d <= 1.27 and w >= 0.1) or d <= 1.08:
                edges.add((i, j))
        elif (d <= 1.27 and w >= 0.30) or d <= 1.04:
            edges.add((i, j))
    linked = {i for e in edges for i in e}
    for i in sorted(set(heavy) - linked):
        j = min(
            (j for j in heavy if j != i),
            key=lambda j: (ratio(i, j) - values.get(pair(i, j), 0), j),
        )
        edges.add(pair(i, j))
    return edges


def pi_contacts(symbols, metal, edges, degree, values):
    """Protect all contacts of a measured, contiguous π ligand together."""
    sites = {
        i
        for i, s in enumerate(symbols, 1)
        if s == "C"
        and degree[i] in (3, 4)  # two or three ligand neighbours plus the metal
        and pair(metal, i) in edges
    }
    return {
        i
        for e in edges
        if e[0] in sites and e[1] in sites and values.get(e, 0) >= 1.10
        for i in e
    }


def optimize(info, values, total, allow_removal=False):
    symbols, metal, coords, positions, base, _, reference, hydrogen, _ = info
    edges = contacts(
        symbols, metal, coords, values, reference, hydrogen, positions, allow_removal
    )
    plan = Problem()
    # Keep ordinary ligand single bonds unless incompatible with valence.
    # Charge balance and bond measurements select among equal edit counts.
    variables = {}
    states = {}
    degree = Counter(i for e in edges for i in e)
    pi_sites = (
        set() if reference else pi_contacts(symbols, metal, edges, degree, values)
    )
    # A written R₂S–O⁻ with three single bonds at S has an S⁺ donor.
    positive_sulfur = {
        i
        for e, n in reference.items()
        for i, j in (e, e[::-1])
        if n == 1
        and symbols[i - 1] in ("S", "Se")
        and (base[i - 1] == 1 or (symbols[j - 1] == "O" and base[j - 1] == -1))
    }
    # Terminal metal carbonyls use [C-]#[O+] with carbon donating to
    # the metal. Some API strings instead carry inverted ionic charges.
    carbonyls = {
        c
        for edge, n in reference.items()
        for c, o in (edge, edge[::-1])
        if n == 3
        and symbols[c - 1] == "C"
        and symbols[o - 1] == "O"
        and degree[c] == 2
        and degree[o] == 1
        and reference.get(pair(c, metal)) == 1
    }
    ar_sites = set()
    big = 1000 * len(symbols)
    # A change to a declared CSD order costs more than the entire secondary
    # objective for this complex. Ordinary M-single to donor conversion is free.
    for edge in sorted(edges):
        i, j = edge
        raw = reference.get(edge)
        h = "H" in (symbols[i - 1], symbols[j - 1])
        at_metal = metal in edge
        other = j if i == metal else i
        pi_contact = at_metal and other in pi_sites
        w = values.get(edge)
        choices = [1] if h else [1, 2] if raw == 1.5 else [1, 2, 3]
        if at_metal:
            choices.append(9)
            if (
                other in carbonyls
                or pi_contact
                or (
                    symbols[other - 1] in {"F", "Cl", "Br", "I"}
                    and degree[other] == 1
                    and raw not in (2, 3)
                )
            ):
                choices = [9]
        added = bool(reference) and not raw and not h
        may_drop = (added and allow_removal) or (
            (allow_removal or (not reference and not h))
            and min(degree[i], degree[j]) > 1
        )
        if may_drop and not pi_contact:
            choices.append(0)
        key = ("edge", i, j)
        plan.bound(key, 1, 1)
        if raw == 1.5:
            ar_sites.update(edge)
        for order in choices:
            cov = 0 if order == 9 else order
            unchanged = (
                raw is None
                or raw == order
                or (raw == 1 and order == 9)
                or (raw == 1.5 and order in (1, 2, 9))
            )
            if added:
                unchanged = order == 0
            error = 0.0 if w is None else ((1 if order == 9 else order) - w) ** 2
            cost = (0 if unchanged else big) + error
            if at_metal and raw == 1.5 and order != 9:
                cost += 100
            if at_metal and raw in (2, 3) and not unchanged:
                # Favor preserving the metal multiple bond at equal edit count.
                cost += 100
            if order == 0 and not added:
                if reference:
                    cost += 2
                elif not at_metal:
                    cost += 2.5
                elif w is not None and symbols[other - 1] in (
                    "N",
                    "O",
                    "P",
                    "S",
                    "As",
                    "Se",
                ):
                    # A low measured WBO is common for neutral donors. Retain
                    # their candidate contact when the detached state permits.
                    cost += 1
                else:
                    cost += 0.65
            if (
                not reference
                and at_metal
                and w is None
                and order
                and symbols[other - 1] == "C"
                and not pi_contact
            ):
                # Proximity alone also picks up carboxylate centres between
                # the two oxygen donors. Prefer omitting such redundant edges.
                cost += 1
            if order == 9:
                cost += 0.01
            if not reference and at_metal and order == 1 and symbols[other - 1] == "C":
                # Prefer a closed-shell ligand resonance form to placing a
                # charge on carbon solely to sustain a new covalent M–C.
                cost += 2
            terms = {
                key: 1,
                ("sum", i): cov,
                ("sum", j): cov,
                ("degree", i): int(order != 0),
                ("degree", j): int(order != 0),
            }
            if raw == 1.5 and order == 2:
                terms["pi", i] = 1
                terms["pi", j] = 1
            if order == 9:
                terms["donor", other] = 1
            if at_metal and order == 1:
                terms["ordinary", other] = 1
            variables[edge, order] = plan.var(cost, terms)
    for i, s in enumerate(symbols, 1):
        plan.bound(("degree", i), int(degree[i] > 0), np.inf)
        if i == metal:
            continue
        if i in ar_sites:
            plan.bound(("pi", i), 0, 1)
        plan.bound(("sum", i), 0, 0)
        plan.bound(("atom", i), 1, 1)
        plan.bound(("donor", i), -1, 0)
        plan.bound(("ordinary", i), -1, 0)
        for v, q in STATES[s]:
            if v > degree[i] * 3:
                continue
            allowed = DONORS.get(s, {})
            can_donate = allowed.get(v) == q
            if i in positive_sulfur and v == 3:
                can_donate = q == 1
            atom_terms = {
                ("atom", i): 1,
                ("sum", i): -v,
                ("donor", i): -int(can_donate),
                ("ordinary", i): -int(v - 1 not in allowed),
                "charge": q,
            }
            cost = 0.40 * abs(q) + 0.9 * abs(q - base[i - 1]) * (base[i - 1] != 0)
            if s == "C" and q > 0:
                cost += 0.8
            if abs(q) > 1:
                cost += 0.6
            states[i, v, q] = plan.var(cost, atom_terms)
    plan.bound("charge", total, total)
    plan.bound("metal", 1, 1)
    for q in range(-8, 10):
        cost = (
            0.20 * abs(q - base[metal - 1])
            + 0.15 * max(0, abs(q) - 2) ** 2
            + 0.18 * max(0, -q)
        )
        states[metal, 0, q] = plan.var(cost, {"metal": 1, "charge": q})
    result = plan.solve()
    if result is None:
        return None
    charges = [0] * len(symbols)
    for (i, _, q), k in states.items():
        if result[k]:
            charges[i - 1] = q
    orders = {e: n for (e, n), k in variables.items() if n and result[k]}
    return orders, charges


def complete(atoms, source, charge, values, reason, detail, *, case=None):
    raw = source.get("smiles_csd_api") if source else None
    info = inputs(atoms, raw)
    symbols, metal, _, positions, _, _, reference, _, _ = info
    solution = optimize(info, values, charge)
    expanded = solution is None
    if expanded:
        solution = optimize(info, values, charge, True)
    if solution is None:
        raise ValueError("No feasible charge-balanced assignment")
    orders, charges = solution
    unresolved = {
        edge
        for edge, n in reference.items()
        if n == 1.5
        and metal not in edge
        and edge in values
        and orders.get(edge) in (1, 2)
    }
    orders, report, multiples = coordinate(
        symbols,
        metal,
        orders,
        charges,
        unresolved,
        values,
        source=bool(positions),
        inferred=True,
    )
    states = resolve(
        case, atoms, metal, orders, charges, values, mapped=bool(positions)
    )
    states.extend(carbon_doubles(symbols, metal, orders, reference))
    if states:
        detail = {**detail, "ligand_states": states}
    return finalize(
        info,
        source,
        charge,
        values,
        reason,
        detail,
        expanded,
        orders,
        charges,
        unresolved,
        report,
        multiples,
    )


def carbon_doubles(symbols, metal, orders, reference):
    """Record inferred M=C sites separately from preserved source doubles."""
    for carbon in paired_carbenes(symbols, metal, orders):
        if reference.get(pair(metal, carbon)) != 2:
            yield {"kind": "metal_carbon_double", "atoms": [metal, carbon]}


def review_direct(case, source, atoms, charge, values, covalent, limits, report):
    """Keep the direct mapping. Document any ligand exception as an inference."""
    metal = limits["metal"]
    orders = covalent | {pair(metal, i): 9 for i in limits["donors"]}
    charges = limits["charges"]
    states = resolve(case, atoms, metal, orders, charges, values, mapped=True)
    if not states and not any(metal in e and n == 2 for e, n in covalent.items()):
        return covalent, limits, report, None
    info = inputs(atoms, source["smiles_csd_api"])
    if info[3] != limits["source_to_xyz"]:
        raise ValueError(f"{case}: source mapping changed during ligand review")
    states.extend(carbon_doubles(info[0], metal, orders, info[6]))
    if not states:
        return covalent, limits, report, None
    return finalize(
        info,
        source,
        charge,
        values,
        "ligand_state",
        {"ligand_states": states},
        False,
        orders,
        charges,
        {tuple(e) for e in limits["unresolved"]},
        report,
        dict(limits["metal_multiples"]),
    )


def finalize(
    info,
    source,
    charge,
    values,
    reason,
    detail,
    expanded,
    orders,
    charges,
    unresolved,
    report,
    multiples,
):
    """Regenerate the audit from the source and final graph, including ligand edits."""
    symbols, metal, coords, positions, base, bracket, reference, _, mode = info
    if unresolved and "ligand_states" in detail:
        residual = [0] * len(symbols)
        for i, j in unresolved:
            residual[i - 1] += orders[i, j]
            residual[j - 1] += orders[i, j]
        fitted, report = assign(unresolved, residual, values)
        orders.update(fitted)
    charges[metal - 1] += charge - sum(charges)
    donors = sorted(j if i == metal else i for (i, j), n in orders.items() if n == 9)
    covalent = {e: n for e, n in orders.items() if n != 9}
    valences = [0] * len(symbols)
    hydrogens = []
    for (i, j), n in covalent.items():
        valences[i - 1] += n
        valences[j - 1] += n
        for h, k in ((i, j), (j, i)):
            if symbols[h - 1] == "H":
                hydrogens.append([h, k])
    mol = form_graph(symbols, covalent, charges, metal, donors)
    if (
        sum(charges) != charge
        or any(
            a.GetIdx() + 1 != metal and a.HasValenceViolation() for a in mol.GetAtoms()
        )
        or Chem.SanitizeMol(mol, catchErrors=True)
        or any(
            a.GetFormalCharge() != charges[a.GetIdx()]
            or (a.GetIdx() + 1 != metal and a.GetNumRadicalElectrons())
            for a in mol.GetAtoms()
        )
    ):
        raise ValueError("Invalid ligand valence, charge or radical assignment")
    limits = {
        "metal": metal,
        "charges": charges,
        "valences": valences,
        "source_to_xyz": positions,
        "unresolved": [list(e) for e in sorted(unresolved)],
        "donors": donors,
        "metal_multiples": [[i, n] for i, n in multiples.items()],
    }
    if sites := paired_carbenes(symbols, metal, covalent):
        limits["paired_carbenes"] = sites
    edits = []
    mapped = set(positions)
    for i, j in sorted(orders.keys() | reference.keys()):
        before = reference.get((i, j), 0)
        after = orders.get((i, j), 0)
        if (
            before == after
            or (after == 9 and before == multiples.get(j if i == metal else i, 1))
            or (before == 1.5 and after in (1, 2))
            or (mapped and (i not in mapped or j not in mapped))
        ):
            continue
        edits.append([i, j, before, after])
    attached = Counter(j for h, j in hydrogens if h not in mapped)
    formula = source.get("formula_heaviest_fragment") if source else ""
    measured = orders.keys() & values.keys()
    assessment = {
        "reason": reason,
        "detail": detail,
        "mapping": mode,
        "formula_conflict": bool(
            positions and formula and inventory(formula) != (Counter(symbols), charge)
        ),
        "edits": edits,
        "hydrogens": sorted(hydrogens),
        "charges": [
            [i, b, q]
            for i, (b, q) in enumerate(zip(base, charges, strict=True), 1)
            if b != q
        ],
        "bracket_h": sorted(
            [i, n, attached[i]] for i, n in bracket.items() if attached[i] != n
        ),
        "unmeasured": [list(e) for e in sorted(orders.keys() - values.keys())],
        "expanded": expanded,
        "fragments": len(Chem.GetMolFrags(mol)),
        "donors": donors,
        "aromatic": limits["unresolved"],
        "fit": {
            "observed": len(measured),
            "squared_error": math.fsum(
                ((1 if orders[e] == 9 else orders[e]) - values[e]) ** 2
                for e in measured
            ),
        },
        "stretched": [
            [i, j, round(math.dist(coords[i - 1], coords[j - 1]), 6)]
            for i, j in sorted(reference)
            if (i, j) not in values
            and math.dist(coords[i - 1], coords[j - 1])
            > 1.55
            * (TABLE.GetRcovalent(symbols[i - 1]) + TABLE.GetRcovalent(symbols[j - 1]))
        ],
    }
    return covalent, limits, report, assessment
