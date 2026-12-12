"""Map an unmodified CSD SMILES graph onto the original XYZ coordinates."""

import math
from collections import Counter, defaultdict
from itertools import combinations

from rdkit import Chem


class Pending(Exception):
    def __init__(self, reason, **detail):
        super().__init__(reason)
        self.reason = reason
        self.detail = detail


def _graph(elements, counts, edges):
    """Encode H counts as isotopes in a temporary single-bond skeleton."""
    graph = Chem.RWMol()
    for symbol, n in zip(elements, counts, strict=True):
        a = Chem.Atom(symbol)
        a.SetNoImplicit(True)
        # Zero isotope in a query leaves implicit H unspecified.
        if n is not None:
            a.SetIsotope(n + 1)
        graph.AddAtom(a)
    for i, j in edges:
        graph.AddBond(i, j, Chem.BondType.SINGLE)
    graph.UpdatePropertyCache(strict=False)
    return graph


def _pair(a, b):
    return (a, b) if a < b else (b, a)


def _match(src, dst, bonds, lengths, expected, observed, minimum):
    # Automorphisms that preserve all bond orders need no enumeration.
    ranks = Chem.CanonicalRankAtoms(src, breakTies=False)
    types = {_pair(ranks[i], ranks[j]) for i, j, _ in bonds}
    orders = {(_pair(ranks[i], ranks[j]), order) for i, j, order in bonds}
    unique = (
        len(orders) == len(types)
        and src.GetNumBonds() == dst.GetNumBonds()
        and all(a.GetIsotope() for a in src.GetAtoms())
    )
    if src.GetNumBonds() == dst.GetNumBonds():
        # Compare exact skeletons without expanding permutations of identical
        # terminal groups. A failed isomorphism can otherwise be exponential.
        left, right = Chem.Mol(src), Chem.Mol(dst)
        if not all(a.GetIsotope() for a in left.GetAtoms()):
            for atom in (*left.GetAtoms(), *right.GetAtoms()):
                atom.SetIsotope(0)
        if Chem.MolToSmiles(left) != Chem.MolToSmiles(right):
            return ()
        if unique:
            by_rank = {rank: i for i, rank in enumerate(Chem.CanonicalRankAtoms(dst))}
            m = tuple(by_rank[rank] for rank in Chem.CanonicalRankAtoms(src))
            if all(
                dst.GetBondBetweenAtoms(m[i], m[j]) is not None for i, j, _ in bonds
            ) and all(
                src.GetAtomWithIdx(i).GetSymbol() == dst.GetAtomWithIdx(k).GetSymbol()
                and src.GetAtomWithIdx(i).GetIsotope()
                == dst.GetAtomWithIdx(k).GetIsotope()
                for i, k in enumerate(m)
            ):
                return m
    matches = dst.GetSubstructMatches(src, uniquify=False, maxMatches=4097)
    if len(matches) == 4097:
        raise Pending("mapping_limit")

    def score(m):
        # Prefer the indicated implicit H distribution. For alternative edges
        # prefer the shortest total length, then put higher orders on shorter bonds.
        deviation = sum(abs(n - observed[m[i]]) for i, n in enumerate(expected))
        distances = [(lengths[_pair(m[i], m[j])], b) for i, j, b in bonds]
        return (
            deviation,
            math.fsum(d for d, _ in distances),
            math.fsum(d * (b - 1) for d, b in distances),
            m,
        )

    return min(
        (m for m in matches if all(observed[m[i]] >= n for i, n in minimum.items())),
        key=score,
        default=(),
    )


def map_atoms(mol, atoms) -> tuple[dict[int, int], dict[int, int]]:
    """Map zero-based raw atom indices to one-based XYZ, plus XYZ H to parent."""
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    index = {a.GetIdx(): i for i, a in enumerate(heavy)}
    source = [a.GetSymbol() for a in heavy]
    ids = [i for i, a in enumerate(atoms, 1) if a[0] != "H"]
    elements = [atoms[i - 1][0] for i in ids]
    if not heavy or Counter(source) != Counter(elements):
        raise Pending("source_inventory")
    explicit: dict[int, list[int]] = defaultdict(list)
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 1:
            continue
        neighbors = list(a.GetNeighbors())
        if len(neighbors) != 1 or neighbors[0].GetIdx() not in index:
            raise Pending("hydrogen_mapping", source_atom=a.GetIdx() + 1)
        explicit[index[neighbors[0].GetIdx()]].append(a.GetIdx())
    bonds = [
        (index[b.GetBeginAtomIdx()], index[b.GetEndAtomIdx()], b.GetBondTypeAsDouble())
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in index and b.GetEndAtomIdx() in index
    ]
    required = Counter(_pair(source[i], source[j]) for i, j, _ in bonds)
    pos = [tuple(map(float, a[1:])) for a in atoms]
    xyz_h = {}
    attached: dict[int, list[int]] = defaultdict(list)
    for h, atom in enumerate(atoms, 1):
        if atom[0] != "H":
            continue
        nearest = sorted((math.dist(pos[h - 1], pos[i - 1]), i) for i in ids)
        distance, parent = nearest[0]
        if len(nearest) > 1 and nearest[1][0] == distance:
            raise Pending("hydrogen_mapping", xyz_atom=h)
        xyz_h[h] = parent
        attached[parent].append(h)

    expected = [a.GetTotalNumHs(includeNeighbors=True) for a in heavy]
    observed = [len(attached[i]) for i in ids]
    minimum = {i: len(v) for i, v in explicit.items()}
    relaxed = [
        n if a.GetNoImplicit() else None for a, n in zip(heavy, expected, strict=True)
    ]
    src_edges = [(i, j) for i, j, _ in bonds]
    queries = []
    if Counter(zip(source, expected, strict=True)) == Counter(
        zip(elements, observed, strict=True)
    ):
        queries.append(_graph(source, expected, src_edges))
    if relaxed != expected:
        queries.append(_graph(source, relaxed, src_edges))

    table = Chem.GetPeriodicTable()
    radii = [table.GetRcovalent(s) for s in elements]
    lengths = {}
    candidates: dict[tuple, list] = defaultdict(list)
    for i, j in combinations(range(len(ids)), 2):
        key = _pair(elements[i], elements[j])
        if key not in required:
            continue
        d = math.dist(pos[ids[i] - 1], pos[ids[j] - 1])
        if d <= 1.45 * (radii[i] + radii[j]):
            lengths[i, j] = d
            candidates[key].append((d, i, j))
    nearest_edges = [
        (i, j) for key, n in required.items() for _, i, j in sorted(candidates[key])[:n]
    ]
    # If a close contact displaced a longer bond, permit matching against the
    # larger candidate graph. Only bonds present in the raw query are mapped.
    if len(nearest_edges) == len(bonds):
        for edges in (nearest_edges, list(lengths)):
            dst = _graph(elements, observed, edges)
            for src in queries:
                m = _match(src, dst, bonds, lengths, expected, observed, minimum)
                if not m:
                    continue
                mapping = {a.GetIdx(): ids[m[i]] for i, a in enumerate(heavy)}
                for i, hydrogens in explicit.items():
                    for h, j in zip(hydrogens, attached[ids[m[i]]], strict=False):
                        mapping[h] = j
                return mapping, xyz_h
            if len(lengths) == len(bonds):
                break
    raise Pending("atom_mapping", source_h=sum(expected), xyz_h=len(xyz_h))


def _skeleton_matches(source, elements, query, target):
    """Find representatives without materializing large symmetry groups."""
    if len(query) > len(target):
        return ()
    blank = [None] * len(elements)
    left = _graph(source, blank, query)
    right = _graph(elements, blank, target)
    if len(query) == len(target):
        if Chem.MolToSmiles(left) != Chem.MolToSmiles(right):
            return ()
        # Refine domains by symmetry class for exact isomorphisms. This also
        # avoids factorial searches over interchangeable terminal groups.
        for graph in (left, right):
            ranks = Chem.CanonicalRankAtoms(graph, breakTies=False)
            for atom, rank in zip(graph.GetAtoms(), ranks, strict=True):
                atom.SetIsotope(rank + 1)
    # Highly symmetric systems can have millions of equivalent labellings.
    # Sample from each end of the query so terminal permutations at either
    # end cannot monopolize the search for a short placement of early bonds.
    matches = right.GetSubstructMatches(left, uniquify=False, maxMatches=256)
    if len(matches) < 256:
        return matches
    reverse = Chem.RenumberAtoms(left, list(reversed(range(left.GetNumAtoms()))))
    extra = right.GetSubstructMatches(reverse, uniquify=False, maxMatches=256)
    return matches + tuple(m[::-1] for m in extra)


def _ligand_matches(source, elements, bonds, lengths, radii):
    """Match ligand fragments when the XYZ no longer has every CSD contact."""
    near = [(i, j) for (i, j), d in lengths.items() if d <= 1.3 * (radii[i] + radii[j])]
    required = Counter(_pair(source[i], source[j]) for i, j in bonds)
    near = [(i, j) for i, j in near if _pair(elements[i], elements[j]) in required]
    counts = Counter(_pair(elements[i], elements[j]) for i, j in near)
    deficits = required - counts
    # Temporarily omit the fewest source edges needed for spatial matching.
    # All omitted edges remain in the output and contribute to the score.
    for size in range(sum(deficits.values()), 3):
        found = False
        for omitted in combinations(bonds, size):
            lost = Counter(_pair(source[i], source[j]) for i, j in omitted)
            if not deficits <= lost:
                continue
            query = [edge for edge in bonds if edge not in omitted]
            matches = _skeleton_matches(source, elements, query, near)
            if matches:
                found = True
                yield from matches
        if found:
            break


def _shared_hydrogens(parents, links, xyz_h, pos):
    """Match explicit H atoms jointly, including H–H and shared H contacts."""
    if not parents:
        return 0.0, ()
    if len(parents) > len(xyz_h) or not all(parents):
        raise Pending("hydrogen_mapping")

    def distance(i, j):
        return math.dist(pos[i - 1], pos[j - 1])

    # An intact H2 can dissociate from the metal in the XYZ. Match the
    # short H–H unit before considering distances to the metal.
    if len(parents) == 2 and links == [(0, 1)]:
        d, i, j = min((distance(i, j), i, j) for i, j in combinations(xyz_h, 2))
        if d <= 1.05:
            return min(
                (
                    d * d
                    + sum(
                        distance(h, a) ** 2
                        for h, ns in zip(pair, parents, strict=True)
                        for a in ns
                    ),
                    pair,
                )
                for pair in ((i, j), (j, i))
            )
    # Each candidate must give distinct XYZ sites to all source H atoms.
    # Retain extra candidates for dihydrogen ligands alongside other hydrides.
    choices = [
        sorted((sum(distance(h, j) ** 2 for j in ns), h) for h in xyz_h)[
            : len(parents) + 2
        ]
        for ns in parents
    ]

    def assignments(index, taken, cost):
        if index == len(choices):
            yield cost + sum(distance(taken[i], taken[j]) ** 2 for i, j in links), taken
            return
        for d, h in choices[index]:
            if h not in taken:
                yield from assignments(index + 1, (*taken, h), cost + d)

    return min(assignments(0, (), 0.0))


def map_atoms_relaxed(mol, atoms) -> tuple[dict[int, int], dict[int, int]]:
    """Fallback only. Keep source bonds even for stretched or shared contacts."""
    from dataset import TM

    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    index = {a.GetIdx(): i for i, a in enumerate(heavy)}
    source = [a.GetSymbol() for a in heavy]
    ids = [i for i, a in enumerate(atoms, 1) if a[0] != "H"]
    elements = [atoms[i - 1][0] for i in ids]
    if not heavy or Counter(source) != Counter(elements):
        raise Pending("source_inventory")
    expected = [a.GetTotalNumHs(includeNeighbors=True) for a in heavy]
    pos = [tuple(map(float, a[1:])) for a in atoms]
    xyz_h = {
        h: min(ids, key=lambda j: math.dist(pos[h - 1], pos[j - 1]))
        for h, atom in enumerate(atoms, 1)
        if atom[0] == "H"
    }
    observed = Counter(xyz_h.values())
    radii = [Chem.GetPeriodicTable().GetRcovalent(s) for s in elements]
    lengths = {
        (i, j): math.dist(pos[ids[i] - 1], pos[ids[j] - 1])
        for i, j in combinations(range(len(ids)), 2)
    }
    roles = {
        (index[b.GetBeginAtomIdx()], index[b.GetEndAtomIdx()]): b.GetBondTypeAsDouble()
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in index and b.GetEndAtomIdx() in index
    }
    metals = {i for i, a in enumerate(heavy) if a.GetAtomicNum() in TM}
    ligand = [(i, j) for i, j in roles if i not in metals and j not in metals]
    candidates: dict[tuple, list] = defaultdict(list)
    for (i, j), d in lengths.items():
        candidates[_pair(elements[i], elements[j])].append((d, i, j))

    explicit = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 1]
    parents = [
        [index[n.GetIdx()] for n in a.GetNeighbors() if n.GetAtomicNum() != 1]
        for a in explicit
    ]
    links = [
        (i, j)
        for i, j in combinations(range(len(explicit)), 2)
        if mol.GetBondBetweenAtoms(explicit[i].GetIdx(), explicit[j].GetIdx())
    ]
    placements = {}

    def hydrogen_sites(m):
        sites = tuple(tuple(ids[m[i]] for i in ns) for ns in parents)
        if sites not in placements:
            placements[sites] = _shared_hydrogens(sites, links, xyz_h, pos)
        return placements[sites]

    def score(m):
        distances = [
            (lengths[_pair(m[i], m[j])], order) for (i, j), order in roles.items()
        ]
        return (
            math.fsum(d * d for d, _ in distances) + hydrogen_sites(m)[0],
            sum(abs(expected[i] - observed[ids[j]]) for i, j in enumerate(m)),
            math.fsum(d * (order - 1) for d, order in distances),
            m,
        )

    for query in (list(roles), ligand):
        required = Counter(_pair(source[i], source[j]) for i, j in query)
        target = [
            (i, j)
            for key, n in required.items()
            for _, i, j in sorted(candidates[key])[:n]
        ]
        matches = _skeleton_matches(source, elements, query, target)
        if matches:
            selected = min(matches, key=score)
            break
    else:
        selected = min(
            _ligand_matches(source, elements, ligand, lengths, radii),
            key=score,
            default=(),
        )
        if not selected:
            raise Pending("atom_mapping")
    mapping = {a.GetIdx(): ids[selected[i]] for i, a in enumerate(heavy)}
    _, hydrogens = hydrogen_sites(selected)
    for a, h, neighbors in zip(explicit, hydrogens, parents, strict=True):
        mapping[a.GetIdx()] = h
        xyz_h[h] = min(
            (ids[selected[i]] for i in neighbors),
            key=lambda j: math.dist(pos[h - 1], pos[j - 1]),
        )
    return mapping, xyz_h
