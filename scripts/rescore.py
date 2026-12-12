"""Compare upstream tmQMg SMILES with the released V3000 graphs."""

import argparse
import csv
import json
import multiprocessing as mp
import sys
from importlib.metadata import version
from multiprocessing.connection import Connection, wait
from pathlib import Path
from time import monotonic

from molgr.utils.equivalence import evaluate_equivalence
from rdkit import Chem, rdBase

from dataset import ROOT, TM

OPTIONS = {
    "use_chirality": False,
    "ignore_metal_coordination_bonds": True,
    "max_resonance": 100000,
    "comparison_timeout_seconds": 60,
}
LABELS = {
    "equivalent": "Equivalent",
    "not_equivalent": "Not equivalent",
    "inconclusive": "Inconclusive",
}


def equivalence_reference(mol):
    """Translate the SDF singlet convention on a copy for native comparison."""
    case = mol.GetProp("CASE_ID")
    ref = Chem.Mol(mol)
    metals = []
    for atom in ref.GetAtoms():
        atom.SetNoImplicit(True)
        if atom.GetAtomicNum() in TM:
            metals.append(atom)
    ref.UpdatePropertyCache(strict=False)
    if len(metals) != 1 or ref.GetProp("INPUT_MULTIPLICITY") != "1":
        raise ValueError(f"{case}: expected a single-metal singlet reference")
    metal = metals[0]
    sites = []
    for bond in metal.GetBonds():
        carbon = bond.GetOtherAtom(metal)
        if bond.GetBondType() != Chem.BondType.DOUBLE or carbon.GetAtomicNum() != 6:
            continue
        if (
            carbon.GetFormalCharge()
            or carbon.GetNumRadicalElectrons()
            or sum(b.GetBondTypeAsDouble() for b in carbon.GetBonds()) != 4
        ):
            raise ValueError(f"{case}: invalid M=C carbon")
        sites.append(carbon.GetIdx() + 1)
    expected = json.dumps(sorted(sites), separators=(",", ":")) if sites else None
    actual = ref.GetProp("PAIRED_CARBENES") if ref.HasProp("PAIRED_CARBENES") else None
    if actual != expected:
        raise ValueError(f"{case}: PAIRED_CARBENES disagrees with the reference graph")
    for site in sites:
        atom = ref.GetAtomWithIdx(site - 1)
        atom.SetIntProp("MOLGR_UNPAIRED_ELECTRON_COUNT", 0)
        atom.SetBoolProp("MOLGR_UNRESOLVED_TWO_ELECTRON_CENTER", False)
    return ref


def compare(smiles, reference, options):
    if not smiles:
        return "Missing label", "Missing upstream SMILES"
    upstream = Chem.MolFromSmiles(smiles)
    if upstream is None:
        return "Unreadable label", "RDKit could not parse upstream SMILES"
    result = evaluate_equivalence(Chem.AddHs(upstream), reference, **options)
    return LABELS[result.decision.value], result.reason


def worker(pipe, options):
    with pipe, rdBase.BlockLogs():
        pipe.send(None)  # Imports are outside the per-comparison budget.
        while (task := pipe.recv()) is not None:
            smiles, reference = task
            pipe.send(compare(smiles, Chem.Mol(reference), options))


def comparisons(records, policy, *, jobs=1):
    """Run at most one comparison per process and emit rows in input order."""
    options = dict(policy)
    timeout = options.pop("comparison_timeout_seconds")
    context = mp.get_context("spawn")
    workers = {}
    busy: dict[Connection, tuple[int, tuple, float]] = {}
    done = {}
    tasks = enumerate(records)
    next_output = 0

    def start():
        pipe, remote = context.Pipe()
        process = context.Process(target=worker, args=(remote, options))
        process.start()
        remote.close()
        workers[pipe] = process

    def stop(pipe):
        process = workers.pop(pipe)
        if process.is_alive():
            process.kill()
        process.join()
        pipe.close()

    try:
        for _ in range(jobs):
            start()
        while workers:
            deadline = min((end for _, _, end in busy.values()), default=None)
            ready = wait(
                list(workers),
                timeout=None if deadline is None else max(0, deadline - monotonic()),
            )
            for pipe in list(workers):
                if pipe in ready:
                    try:
                        result = pipe.recv()
                    except EOFError as error:
                        case = busy[pipe][1][0] if pipe in busy else "startup"
                        raise RuntimeError(
                            f"{case}: comparison worker exited"
                        ) from error
                    if pipe in busy:
                        i, record, _ = busy.pop(pipe)
                        done[i] = (*record[:-2], *result)
                    task = next(tasks, None)
                    if task is None:
                        pipe.send(None)
                        workers.pop(pipe).join()
                        pipe.close()
                        continue
                    i, record = task
                    # RDKit's default multiprocessing pickle drops atom properties.
                    smiles, reference = record[-2:]
                    pipe.send(
                        (
                            smiles,
                            reference.ToBinary(Chem.PropertyPickleOptions.AtomProps),
                        )
                    )
                    busy[pipe] = i, record, monotonic() + timeout
                elif pipe in busy and monotonic() >= busy[pipe][2]:
                    # A native call can outlive a Python alarm. Replace just
                    # this worker, keeping the other comparisons in flight.
                    i, record, _ = busy.pop(pipe)
                    stop(pipe)
                    reason = f"Comparison timed out after {timeout} s"
                    row = (*record[:-2], "Inconclusive", reason)
                    done[i] = row
                    start()
            while next_output in done:
                yield done.pop(next_output)
                next_output += 1
    finally:
        for pipe in list(workers):
            stop(pipe)


def records_for(parts, requested, *, root=ROOT):
    """Prepare explicit-atom references with the recorded carbene pairs."""
    for part in parts:
        if requested and not any(
            part["first"] <= case <= part["last"] for case in requested
        ):
            continue
        with (root / part["sdf"]).open("rb") as stream:
            for mol in Chem.ForwardSDMolSupplier(
                stream, sanitize=False, removeHs=False
            ):
                if mol is None:
                    raise ValueError(f"Unreadable reference in {part['sdf']}")
                case = mol.GetProp("CASE_ID")
                if requested and case not in requested:
                    continue
                smiles = (
                    mol.GetProp("UPSTREAM_SMILES")
                    if mol.HasProp("UPSTREAM_SMILES")
                    else ""
                )
                yield case, smiles, equivalence_reference(mol)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ids", nargs="*", help="CSD IDs (default: all scoring targets)")
    parser.add_argument("--root", type=Path, default=ROOT, help="dataset root")
    parser.add_argument("--jobs", type=int, default=1, help="parallel comparisons")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    manifest = json.loads((args.root / "manifest.json").read_bytes())
    requested = {case.upper() for case in args.ids}
    parts = manifest["parts"]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    records = records_for(parts, requested, root=args.root)
    writer.writerow(("id", "recomputed", "reason"))
    seen = set()
    for row in comparisons(records, OPTIONS, jobs=args.jobs):
        writer.writerow(row)
        seen.add(row[0])
    if missing := requested - seen:
        raise ValueError(f"No comparison available for {', '.join(sorted(missing))}")
    print(f"MolGR {version('molgr')}: {len(seen)} comparisons.", file=sys.stderr)


if __name__ == "__main__":
    main()
