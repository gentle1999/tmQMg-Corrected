"""Map the same-ID raw CSD structure and encode closed-shell coordination."""

import re
from collections import Counter

from rdkit import Chem

from atom_mapping import Pending, map_atoms
from coordination import coordinate, pair, paired_carbenes
from dataset import TM, explicit_h_parser
from wbo import assign


def inventory(formula):
    match = re.fullmatch(r"((?:[A-Z][a-z]?\d+ *)+)(?:(\d*)([+-]))?", formula.strip())
    if not match:
        raise Pending("missing_formula")
    q = int(match[3] + (match[2] or "1")) if match[3] else 0
    return Counter(
        {s: int(n) for s, n in re.findall(r"([A-Z][a-z]?)(\d+)", match[1])}
    ), q


def aromatic_valences(mol, mapping, unresolved, metal, size):
    """Derive aromatic valence sums only. Do not adopt a Kekulé placement."""
    for separate in (False, True):
        trial = Chem.RWMol(mol)
        if separate:
            for b in list(trial.GetAtomWithIdx(metal).GetBonds()):
                if b.GetBondType() == Chem.BondType.SINGLE:
                    trial.RemoveBond(metal, b.GetOtherAtomIdx(metal))
        trial.UpdatePropertyCache(strict=False)
        try:
            Chem.Kekulize(trial, clearAromaticFlags=True)
        except (ValueError, RuntimeError):
            continue
        residual = [0] * size
        degree = [0] * size
        for b in trial.GetBonds():
            i, j = pair(mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()])
            if (i, j) not in unresolved:
                continue
            n = b.GetBondTypeAsDouble()
            if n not in (1, 2):
                raise Pending("aromatic_valence")
            for k in (i - 1, j - 1):
                residual[k] += int(n)
                degree[k] += 1
        if all(v - d in (0, 1) for v, d in zip(residual, degree, strict=True)):
            return residual
    raise Pending("aromatic_valence")


def form_graph(symbols, orders, charges, metal, donors):
    mol = Chem.RWMol()
    for s, q in zip(symbols, charges, strict=True):
        a = Chem.Atom(s)
        a.SetFormalCharge(q)
        a.SetNoImplicit(True)
        mol.AddAtom(a)
    for (i, j), b in sorted(orders.items()):
        mol.AddBond(i - 1, j - 1, Chem.BondType.values[b])
    for donor in donors:
        mol.AddBond(donor - 1, metal - 1, Chem.BondType.DATIVE)
    mol.UpdatePropertyCache(strict=False)
    return mol


def balance(symbols, orders, valences, charges, metal, total, donors):
    # Ordinary CSD single bonds to the metal count once at both endpoints.
    # Complete neutral unlabelled sites that need formal charges to carry
    # their specified bonds, without changing the bonds themselves.
    for i, (s, v, q) in enumerate(zip(symbols, valences, charges, strict=True)):
        if q or i + 1 == metal:
            continue
        if (s in ("N", "P", "As") and v == 4) or (s in ("O", "S", "Se") and v == 3):
            charges[i] = 1
        elif s == "B" and v == 4:
            charges[i] = -1
    charges[metal - 1] += total - sum(charges)
    mol = form_graph(symbols, orders, charges, metal, donors)
    for atom in mol.GetAtoms():
        if atom.GetIdx() + 1 != metal and atom.HasValenceViolation():
            raise Pending(
                "valence_check",
                xyz_atom=atom.GetIdx() + 1,
                element=atom.GetSymbol(),
                valence=valences[atom.GetIdx()],
            )
    status = Chem.SanitizeMol(mol, catchErrors=True)
    if status:
        raise Pending("valence_check", step=str(status))
    for a in mol.GetAtoms():
        k = a.GetIdx()
        if a.GetFormalCharge() != charges[k] or (
            k + 1 != metal and a.GetNumRadicalElectrons()
        ):
            raise Pending(
                "valence_check", xyz_atom=k + 1, element=symbols[k], valence=valences[k]
            )


def reconstruct(source, atoms, charge, values):
    symbols = [a[0] for a in atoms]
    counts, q = inventory(source["formula_heaviest_fragment"])
    if counts != Counter(symbols) or q != charge:
        raise Pending("formula_mismatch", xyz=dict(Counter(symbols)), formula_charge=q)
    mol = Chem.MolFromSmiles(
        source["smiles_csd_api"], explicit_h_parser(sanitize=False)
    )
    if mol is None:
        raise Pending("unreadable_source")
    mol.UpdatePropertyCache(strict=False)
    if Chem.GetFormalCharge(mol) != charge:
        raise Pending("source_charge", source_charge=Chem.GetFormalCharge(mol))
    metals = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in TM]
    if len(metals) != 1 or len(Chem.GetMolFrags(mol)) != 1:
        raise Pending("fragment_scope")
    mapping, xyz_h = map_atoms(mol, atoms)
    metal = mapping[metals[0]]
    charges = [0] * len(atoms)
    for a in mol.GetAtoms():
        charges[mapping[a.GetIdx()] - 1] = a.GetFormalCharge()
    fixed = {pair(i, j): 1 for i, j in xyz_h.items()}
    unresolved = set()
    for b in mol.GetBonds():
        edge = pair(mapping[b.GetBeginAtomIdx()], mapping[b.GetEndAtomIdx()])
        if b.GetBondType() == Chem.BondType.AROMATIC:
            if metal in edge:
                raise Pending("metal_aromatic", edge=list(edge))
            unresolved.add(edge)
        elif b.GetBondTypeAsDouble() in (1, 2, 3):
            fixed[edge] = int(b.GetBondTypeAsDouble())
        else:
            raise Pending("unrecognized_bond_type", bond=str(b.GetBondType()))
    residual = [0] * len(atoms)
    if unresolved:
        missing = unresolved - values.keys()
        if missing:
            raise Pending("missing_aromatic_wbo", edges=sorted(missing))
        residual = aromatic_valences(mol, mapping, unresolved, metals[0], len(atoms))
    resolved, _ = assign(unresolved, residual, values)
    all_orders, report, multiples = coordinate(
        symbols,
        metal,
        fixed | resolved,
        charges,
        unresolved,
        values,
        source=True,
        inferred=False,
    )
    orders = {e: n for e, n in all_orders.items() if n != 9}
    donors = sorted(
        j if i == metal else i for (i, j), n in all_orders.items() if n == 9
    )
    valences = [0] * len(atoms)
    for (i, j), n in orders.items():
        valences[i - 1] += n
        valences[j - 1] += n
    balance(symbols, orders, valences, charges, metal, charge, donors)
    constraints = {
        "valences": valences,
        "charges": charges,
        "metal": metal,
        "donors": donors,
        "metal_multiples": [[i, n] for i, n in multiples.items()],
        "source_to_xyz": [mapping[i] for i in range(mol.GetNumAtoms())],
        "unresolved": [list(e) for e in sorted(unresolved)],
    }
    if sites := paired_carbenes(symbols, metal, orders):
        constraints["paired_carbenes"] = sites
    return orders, constraints, report


def mol_block(case, atoms, orders, constraints):
    metal = constraints["metal"]
    mol = form_graph(
        [a[0] for a in atoms],
        orders,
        constraints["charges"],
        metal,
        constraints["donors"],
    )
    conf = Chem.Conformer(len(atoms))
    for i, xyz in enumerate(atoms):
        conf.SetAtomPosition(i, tuple(map(float, xyz[1:])))
    mol.AddConformer(conf)
    mol.SetProp("_Name", case)
    Chem.AssignStereochemistryFrom3D(mol)
    block = Chem.MolToMolBlock(mol, kekulize=False, forceV3000=True)
    # RDKit wraps the optional VAL field above 14. Keep the actual bonds
    # authoritative and suppress that field on highly coordinated centers.
    if constraints["valences"][metal - 1] + len(constraints["donors"]) > 14:
        lines = block.splitlines(keepends=True)
        index = lines.index("M  V30 BEGIN ATOM\n") + metal
        lines[index] = re.sub(r" VAL=-?\d+", "", lines[index])
        block = "".join(lines)
    return block
