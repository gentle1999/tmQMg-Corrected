"""Assign donor contacts using the detached ligand, including shared π systems."""

from collections import Counter, defaultdict
from functools import cache

from atom_mapping import Pending
from wbo import assign

# Charge of an atom at a given covalent sum after a metal single is removed.
# The integer solver can also use these states before contact normalization.
DONORS = {
    "H": {0: -1, 1: 0},
    "C": {3: -1, 4: 0},
    "Si": {3: -1, 4: 0},
    "N": {1: -2, 2: -1, 3: 0},
    "O": {0: -2, 1: -1, 2: 0},
}
for symbol in ("P", "As", "Sb"):
    DONORS[symbol] = {1: -2, 2: -1, 3: 0, 5: 0}
for symbol in ("S", "Se", "Te"):
    DONORS[symbol] = {0: -2, 1: -1, 2: 0, 3: -1, 4: 0, 5: -1}
for symbol in ("F", "Cl", "Br", "I"):
    DONORS[symbol] = {0: -1, 1: 0}

# Closed-shell donor states for a metal multiple bond. The keys are the
# remaining ligand bond sums, not the WBO or the initial metal bond order.
MULTIPLE_DONORS = {
    # A terminal M=B–R borylene has neutral, three-valent boron. Its
    # electron-deficient valence is allowed without forcing an octet.
    "B": {2: -3},
    "C": {1: -3, 3: -1},
    "Si": {2: -2, 3: -1},
}
for symbol in ("N", "P", "As"):
    MULTIPLE_DONORS[symbol] = {0: -3, 1: -2, 2: -1}
for symbol in ("O", "S", "Se"):
    MULTIPLE_DONORS[symbol] = {0: -2, 1: -1}


def pair(i, j):
    return (i, j) if i < j else (j, i)


def paired_carbenes(symbols, metal, orders):
    """M=C carbons that retain a pair when the metal is removed (XYZ indices)."""
    sites = []
    for (i, j), order in orders.items():
        if order == 2 and metal in (i, j):
            carbon = j if i == metal else i
            if symbols[carbon - 1] == "C":
                sites.append(carbon)
    return sorted(sites)


def match_pi(edges, required, optional, values):
    """Cover required π sites and as many bound sites as possible, then fit WBO."""
    adjacency: dict[int, set[int]] = defaultdict(set)
    for i, j in edges:
        if i in required | optional and j in required | optional:
            adjacency[i].add(j)
            adjacency[j].add(i)

    @cache
    def best(sites):
        if not sites:
            return (0, 0, ())
        i = min(sites, key=lambda a: (a in optional, len(adjacency[a] & sites), a))
        rest = sites - {i}
        answer = best(rest) if i in optional else None
        for j in sorted(adjacency[i] & rest):
            suffix = best(rest - {j})
            if suffix is None:
                continue
            e = pair(i, j)
            trial = (
                suffix[0] + 1,
                suffix[1] + round(values.get(e, 1) * 10**14),
                (e,) + suffix[2],
            )
            if answer is None or trial[:2] > answer[:2]:
                answer = trial
        return answer

    remaining = set(optional)
    while remaining:
        start = min(remaining)
        sites = {start}
        stack = [start]
        while stack:
            i = stack.pop()
            stack.extend(adjacency[i] - sites)
            sites.update(adjacency[i])
        remaining -= sites
        result = best(frozenset(sites))
        if result is None:
            raise ValueError("Cannot cover required aromatic sites")
        yield sites, set(result[2])
    best.cache_clear()


def ligand_pi(symbols, contacts, cov, valence, aromatic, values, source):
    # A metal contact cannot satisfy a ring's π valence. Reopen aromatic
    # positions as a group. Keep the demands on non-donor ligand sites fixed.
    edges = set(aromatic)
    if not source:
        edges.update(
            e
            for e, n in cov.items()
            if n in (1, 2)
            and all(i in contacts and symbols[i - 1] == "C" for i in e)
            and (n == 2 or values.get(e, 0) >= 1.10)
        )
    extra = Counter(i for e in edges if cov[e] == 2 for i in e)
    bound = {i for e in edges for i in e if i in contacts}
    optional = {
        i
        for i in bound
        if (symbols[i - 1], valence[i] - extra[i])
        in (("C", 3), ("N", 2), ("P", 2), ("As", 2))
    }
    if not optional or any(n > 1 for n in extra.values()):
        return
    for sites, doubles in match_pi(edges, set(extra) - optional, optional, values):
        for e in edges:
            i, j = e
            if i in sites and j in sites:
                n = 1 + int(e in doubles)
                valence[i] += n - cov[e]
                valence[j] += n - cov[e]
                cov[e] = n


def pyridine_oxides(symbols, metal, neighbors, aromatic, cov, charges, residual):
    """Require one π bond per C5N ring atom in a pyridine N-oxide.

    Unsanitized API strings can write On1ccccc1 without the N⁺/O⁻ pair.
    Only reopen aromatic sites, never an explicit ligand bond or an O–H.
    """

    def rings(path):
        if len(path) == 6:
            if pair(path[0], path[-1]) in aromatic:
                yield path
            return
        for i in sorted(neighbors[path[-1]]):
            if (
                i not in path
                and symbols[i - 1] == "C"
                and pair(i, path[-1]) in aromatic
                and len(neighbors[i]) == 3
                and metal not in neighbors[i]
                and all(
                    pair(i, j) in aromatic or cov[pair(i, j)] == 1 for j in neighbors[i]
                )
            ):
                yield from rings((*path, i))

    for n, el in enumerate(symbols, 1):
        if el != "N" or not residual[n - 1] or len(neighbors[n]) != 3:
            continue
        for o in neighbors[n]:
            if (
                symbols[o - 1] != "O"
                or neighbors[o] - {n, metal}
                or cov[pair(n, o)] != 1
                or pair(n, o) in aromatic
            ):
                continue
            ring = next(rings((n,)), None)
            if ring:
                charges[o - 1] = -1
                for i in ring:
                    charges[i - 1] = int(i == n)
                    residual[i - 1] = 1 + sum(
                        pair(i, j) in aromatic for j in neighbors[i]
                    )


def coordinate(symbols, metal, orders, charges, aromatic, values, *, source, inferred):
    """Finalize a fresh raw or inferred graph before writing any SDF fields."""
    neighbors: dict[int, set[int]] = defaultdict(set)
    for i, j in orders:
        neighbors[i].add(j)
        neighbors[j].add(i)
    # A terminal CO or isocyanide needs the paired charges even when an
    # independent WBO-only fit initially favored a double bond.
    if not source:
        for c in sorted(neighbors[metal]):
            if symbols[c - 1] != "C" or len(neighbors[c]) != 2:
                continue
            x = next(iter(neighbors[c] - {metal}))
            el = symbols[x - 1]
            tail = neighbors[x] - {c}
            edge = pair(c, x)
            if (el == "O" and not tail) or (
                el == "N"
                and len(tail) <= 1
                and values.get(edge, 0) >= 2.0
                and all(orders[pair(x, r)] == 1 for r in tail)
            ):
                orders[pair(metal, c)] = 9
                orders[edge] = 3
                charges[x - 1] = 1 if el == "O" or tail else 0
    contacts = {i for i in neighbors[metal] if orders[pair(metal, i)] in (1, 9)}
    cov = {e: n for e, n in orders.items() if not (metal in e and n in (1, 9))}
    valence: Counter[int] = Counter()
    for (i, j), n in cov.items():
        valence[i] += n
        valence[j] += n
    ligand_pi(symbols, contacts, cov, valence, aromatic, values, source)
    # Keep multiple bonds out of the π-site search above. Retain the assigned
    # order for audit even when it is encoded by charge and a directed contact.
    multiples = {}
    for i in sorted(neighbors[metal] - contacts):
        edge = pair(metal, i)
        n = cov[edge]
        element, detached = symbols[i - 1], valence[i] - n
        # Temporarily separate M=C as well to test for a ligand ylide.
        if n in (2, 3) and (
            detached in MULTIPLE_DONORS.get(element, {})
            or (element == "C" and detached == 2)
        ):
            multiples[i] = n
            contacts.add(i)
            del cov[edge]
            valence[i] -= n
            valence[metal] -= n
    # Prefer a closed-shell ylide when stabilized by an adjacent lone pair.
    # Otherwise the metal double bond completes the neutral carbon's valence.
    for c in sorted(contacts):
        if symbols[c - 1] != "C" or valence[c] != 2:
            continue
        options = [
            i
            for i in neighbors[c] - {metal}
            if i not in neighbors[metal]
            and charges[i - 1] == 0
            and (symbols[i - 1], valence[i])
            in {("N", 3), ("P", 3), ("O", 2), ("S", 2), ("Se", 2)}
            and cov[pair(c, i)] == 1
        ]
        if not options:
            continue
        i = max(options, key=lambda a: (values.get(pair(c, a), 0), -a))
        e = pair(c, i)
        if not inferred and e not in aromatic:
            raise Pending("carbene_resonance", xyz_atom=c, neighbor=i)
        cov[e] = 2
        valence[c] += 1
        valence[i] += 1
        charges[i - 1] = 1
    for i in sorted(contacts):
        el = symbols[i - 1]
        if el == "C" and valence[i] == 2:
            cov[pair(i, metal)] = 2
            charges[i - 1] = 0
            multiples.pop(i, None)
            continue
        if el == "H" and valence[i] == 0:
            charges[i - 1] = 0
            cov[pair(i, metal)] = 1
            continue
        states = MULTIPLE_DONORS if i in multiples else DONORS
        q = states.get(el, {}).get(valence[i])
        if (
            el in ("S", "Se")
            and valence[i] == 3
            and (
                charges[i - 1] == 1
                or any(
                    symbols[j - 1] == "O"
                    and charges[j - 1] == -1
                    and cov[pair(i, j)] == 1
                    for j in neighbors[i] - {metal}
                )
            )
        ):
            q = 1
        if el == "B" and valence[i] == 4 and charges[i - 1] == -1:
            q = -1
        if q is None:
            cov[pair(i, metal)] = 1
            continue
        charges[i - 1] = q
        if el == "C" and valence[i] == 3:
            for x in neighbors[i] - {metal}:
                if cov[pair(i, x)] == 3 and (symbols[x - 1], valence[x]) in {
                    ("O", 3),
                    ("N", 4),
                }:
                    charges[x - 1] = 1
        cov[pair(i, metal)] = 9
    residual = [0] * len(symbols)
    for i, j in aromatic:
        residual[i - 1] += cov[i, j]
        residual[j - 1] += cov[i, j]
    if aromatic and "O" in symbols:
        pyridine_oxides(symbols, metal, neighbors, aromatic, cov, charges, residual)
    fitted, report = assign(aromatic, residual, values)
    cov.update(fitted)
    return cov, report, multiples
