"""Assign integer bond orders by constrained least squares against g-xTB WBOs."""

import math
from collections import Counter, defaultdict
from functools import cache
from itertools import product

Edge = tuple[int, int]
SCALE = 10**15
GRAPH_SOURCE = "CSD smiles_csd_api"


def _weight(value: float) -> int:
    # Restore the precision of the original WBO file, exactly as in check_run.
    decimals = 15 if value < 1 else 14
    return int(f"{value:.{decimals}f}".replace(".", "")) * 10 ** (15 - decimals)


def _solve(sites, neighbors, demand, values):
    """Eliminate an atom at a time, memoizing the remaining valence demands."""
    index = {site: i for i, site in enumerate(sorted(sites))}
    links: list[list] = [[] for _ in index]
    for i, u in index.items():
        for v in sorted(neighbors[i]):
            edge = min(i, v), max(i, v)
            w = _weight(values[edge])
            # Cost relative to a single bond. Sites with no remaining demand
            # implicitly leave all their unused edges single.
            costs = tuple((b - 1) * ((b + 1) * SCALE - 2 * w) for b in (1, 2, 3))
            links[u].append((index[v], edge, costs))

    @cache
    def best(state):
        if not any(state):
            return 0, ()
        # A site with few remaining neighbors often has a forced assignment.
        u = min(
            (i for i, n in enumerate(state) if n),
            key=lambda i: sum(bool(state[v]) for v, *_ in links[i]),
        )
        active = [item for item in links[u] if state[item[0]]]
        ranges = [range(min(state[u], state[v], 2) + 1) for v, *_ in active]
        result = None
        # Visit assignments in XYZ index order and keep the first exact minimum.
        for extras in product(*ranges):
            if sum(extras) != state[u]:
                continue
            rest = list(state)
            rest[u] = 0
            cost = 0
            assigned = []
            for (v, edge, costs), n in zip(active, extras, strict=True):
                rest[v] -= n
                cost += costs[n]
                if n:
                    assigned.append((edge, n + 1))
            suffix = best(tuple(rest))
            if suffix is None:
                continue
            cost += suffix[0]
            if result is None or cost < result[0]:
                result = cost, tuple(assigned) + suffix[1]
        return result

    result = best(tuple(demand[i] for i in index))
    best.cache_clear()
    if result is None:
        raise ValueError("Infeasible valences")
    chosen = dict(result[1])
    return {(i, j): chosen.get((i, j), 1) for i in sites for j in neighbors[i] if i < j}


def assign(edges: set[Edge], valences: list[int], values: dict[Edge, float]):
    """Start all covalent edges at one and satisfy each atom's valence exactly."""
    if not edges <= values.keys():
        raise ValueError("Missing covalent WBO")
    degree = Counter(i for edge in edges for i in edge)
    demand = {i: v - degree[i] for i, v in enumerate(valences, 1)}
    if min(demand.values()) < 0:
        raise ValueError("Valence smaller than degree")
    neighbors: dict[int, set[int]] = defaultdict(set)
    for i, j in edges:
        if demand[i] and demand[j]:
            neighbors[i].add(j)
            neighbors[j].add(i)
    fitted = dict.fromkeys(sorted(edges), 1)
    unseen = {i for i, n in demand.items() if n}
    while unseen:
        stack = [unseen.pop()]
        sites = set(stack)
        while stack:
            i = stack.pop()
            for j in neighbors[i] - sites:
                sites.add(j)
                unseen.remove(j)
                stack.append(j)
        fitted.update(_solve(sites, neighbors, demand, values))
    return fitted, {
        "observed": len(edges),
        "squared_error": math.fsum((b - values[e]) ** 2 for e, b in fitted.items()),
    }
