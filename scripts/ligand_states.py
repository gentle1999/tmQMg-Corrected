"""Local closed-shell forms for terminal NO and conjugated ligand sites."""

import math
from collections import defaultdict
from itertools import pairwise

from coordination import pair

# Individually reviewed conjugated paths, in one-based XYZ order. The two
# ends gain one unit of bond order and charge. Interior atoms keep their
# valence. Do not extend these assignments to other redox-active ligands.
PATHS: dict[str, tuple[str, list[tuple[int, ...]]]] = {
    # Two imines and the protonated pyridine nitrogens, PII S0277538709004112
    "AGUJOC": ("pyridoxal", [(5, 24, 23, 7, 8, 9), (6, 32, 34, 50, 40, 38)]),
    # Two monoanionic triazenide ligands, DOI 10.1002/zaac.200500460
    "UDAHEN": ("triazenide", [(21, 22), (47, 48)]),
    # GOSMOS also requires both nitrites. MALCAG also contains two triiodides.
    "GOSMOS": ("organic_azide", [(31, 32)]),
    "MALCAG": ("pyridine", [(6, 8, 10, 12, 14, 16)]),
    "KOSZOH": ("pyridine_oxide", [(12, 13)]),
    "EMEROD": ("pyridinium", [(4, 9, 10, 11)]),
    "KUJTOY": ("pyridinium", [(7, 10, 11, 12)]),
    "TURRIJ": ("pyridinium", [(32, 33, 35, 37)]),
    "WIWCEK": ("pyridinium", [(7, 19, 18, 17)]),
}
PHENOLATES = {"ABISEL": (14, 19, 23), "ZEKFEE": (16, 8, 7)}


def angle(a, b, c):
    x, y = math.dist(a, b), math.dist(b, c)
    if not x or not y:
        raise ValueError("Coincident atoms in ligand angle")
    dot = sum((i - j) * (k - j) for i, j, k in zip(a, b, c, strict=True))
    return math.degrees(math.acos(max(-1, min(1, dot / (x * y)))))


def resolve(case, atoms, metal, orders, charges, values, *, mapped):
    """Refine ligand orders and charges only. The caller balances the metal."""
    el = [""] + [a[0] for a in atoms]
    adj: dict[int, set[int]] = defaultdict(set)
    donors = set()
    for (i, j), order in orders.items():
        if metal not in (i, j):
            adj[i].add(j)
            adj[j].add(i)
        elif order == 9:
            donors.add(j if i == metal else i)
    changes = []

    def pos(i):
        return tuple(map(float, atoms[i - 1][1:]))

    def report(kind, *indices, **measurements):
        changes.append({"kind": kind, "atoms": list(indices), **measurements})

    def alternating(path, kind):
        edges = [pair(i, j) for i, j in pairwise(path)]
        if any(orders[e] != 1 + k % 2 for k, e in enumerate(edges)):
            raise ValueError(f"{case}: invalid {kind} path {path}")
        for e in edges:
            orders[e] = 3 - orders[e]
        charges[path[0] - 1] += 1
        charges[path[-1] - 1] += 1
        report(kind, *path)

    for i in sorted(donors):
        # A terminal, near-linear NO has a closed-shell N≡O+ limiting form.
        # Require both geometry and WBO. Test each site in a poly-nitrosyl.
        if el[i] == "N" and len(adj[i]) == 1:
            o = next(iter(adj[i]))
            e = pair(i, o)
            if el[o] != "O" or adj[o] != {i} or o in donors or orders[e] == 3:
                continue
            deg = angle(pos(metal), pos(i), pos(o))
            length = math.dist(pos(i), pos(o))
            wbo = values.get(e)
            if (
                deg >= 160
                and 1.10 < length < 1.24
                and wbo is not None
                and 1.25 < wbo < 2.25
            ):
                orders[e] = 3
                charges[i - 1], charges[o - 1] = 0, 1
                report(
                    "nitrosyl",
                    metal,
                    i,
                    o,
                    angle_deg=round(deg, 6),
                    no_angstrom=round(length, 7),
                    no_wbo=wbo,
                )
        # A second donor double bond would turn the neutral carbene
        # fragment into a dication. Keep the stronger of the two bonds.
        if (
            el[i] == "C"
            and not mapped
            and len(adj[i]) == 2
            and not adj[i] & donors
            and all(
                el[j] in ("N", "S")
                and charges[j - 1] == 1
                and orders[pair(i, j)] == 2
                and pair(i, j) in values
                for j in adj[i]
            )
        ):
            keep, other = sorted(adj[i], key=lambda j: (-values[pair(i, j)], j))
            orders[pair(i, other)] = 1
            charges[other - 1], charges[i - 1] = 0, -1
            report("carbene", keep, i, other)

    for i, symbol in enumerate(el):
        if symbol == "N" and len(adj[i]) in (2, 3):
            oxygens = [o for o in adj[i] if el[o] == "O" and adj[o] == {i}]
            if len(oxygens) != 2 or any(pair(i, o) not in values for o in oxygens):
                continue
            ext = adj[i] - set(oxygens)
            if ext and orders[pair(i, next(iter(ext)))] != 1:
                continue
            if sorted(orders[pair(i, o)] for o in oxygens) not in ([1, 1], [2, 2]):
                continue
            hi, lo = sorted(oxygens, key=lambda o: (-values[pair(i, o)], o))
            orders[pair(i, hi)], orders[pair(i, lo)] = 2, 1
            charges[i - 1], charges[hi - 1], charges[lo - 1] = int(bool(ext)), 0, -1
            report("nitro" if ext else "nitrite", hi, i, lo)
        if (
            symbol == "I"
            and charges[i - 1] == 1
            and len(adj[i]) == 2
            and all(
                el[j] == "I"
                and adj[j] == {i}
                and charges[j - 1] == 0
                and orders[pair(i, j)] == 1
                for j in adj[i]
            )
        ):
            left, right = sorted(adj[i])
            charges[i - 1] = -1
            report("triiodide", left, i, right)
        if symbol != "C" or mapped or i in donors or charges[i - 1] != 1:
            continue
        # The O,O chelate is monoanionic. Compare both possible placements
        # of the enolate double bond by their change in WBO squared error.
        arms = [
            (j, o)
            for j in sorted(adj[i])
            if el[j] == "C"
            and j not in donors
            and len(adj[j]) == 3
            and not charges[j - 1]
            and orders[pair(i, j)] == 1
            for o in adj[j] & donors
            if el[o] == "O"
            and adj[o] == {j}
            and not charges[o - 1]
            and orders[pair(j, o)] == 2
        ]
        if len(arms) == 2 and len(adj[i]) == 3:
            if any(
                pair(i, j) not in values or pair(j, o) not in values for j, o in arms
            ):
                continue
            j, o = max(arms, key=lambda t: values[pair(i, t[0])] - values[pair(*t)])
            kind = "beta_diketonate"
        elif case in PHENOLATES and PHENOLATES[case][0] == i:
            _, j, o = PHENOLATES[case]
            if (j, o) not in arms:
                raise ValueError(f"{case}: missing phenolate carbonyl")
            kind = "phenolate"
        else:
            continue
        orders[pair(i, j)], orders[pair(j, o)] = 2, 1
        charges[i - 1], charges[o - 1] = 0, -1
        report(kind, i, j, o)

    # Two strong outer bonds flanking a weak formal C=C. Only consider
    # anionic N/O endpoints and a pair of neutral interior carbons.
    for i in sorted(donors):
        if el[i] not in ("N", "O") or charges[i - 1] != -1:
            continue
        for j in sorted(adj[i]):
            if el[j] != "C" or charges[j - 1] or values.get(pair(i, j), 0) < 1.55:
                continue
            for k in sorted(adj[j]):
                if (
                    el[k] != "C"
                    or charges[k - 1]
                    or orders[pair(j, k)] != 2
                    or values.get(pair(j, k), 2) > 1.18
                ):
                    continue
                for end in sorted(adj[k] & donors):
                    if (
                        end > i
                        and el[end] in ("N", "O")
                        and charges[end - 1] == -1
                        and values.get(pair(k, end), 0) >= 1.55
                        and orders[pair(i, j)] == orders[pair(k, end)] == 1
                    ):
                        alternating((i, j, k, end), "conjugated_dicarbon")
    if case in PATHS:
        kind, paths = PATHS[case]
        for path in paths:
            alternating(path, kind)
    return changes
