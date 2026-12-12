"""Build a new release tree from pinned primary inputs in an empty directory."""

import argparse
import csv
import hashlib
import json
import multiprocessing as mp
import shutil
from collections import Counter
from functools import cache
from pathlib import Path
from zipfile import ZipFile

from rdkit import rdBase

from coordination import pair
from dataset import CSD_SHA256, ROOT
from infer import MISSING, XYZ_SOURCE, complete, review_direct
from input_checks import screen
from raw import (
    LOG_INDEX,
    check_log_runs,
    check_run,
    file_digest,
    log_archives,
    read_log_index,
    require,
)
from structure import Pending, mol_block, reconstruct
from wbo import GRAPH_SOURCE

SOURCE_KEYS = (
    "dataset",
    "version",
    "upstream_revision",
    "upstream_url",
    "inputs",
    "gxtb_method",
    "gxtb_cases",
    "gxtb_runs",
    "source_csv_sha256",
    "source_xyz_zip_sha256",
    "annotation_license",
)
RUN_KEYS = (
    "cohort",
    "status",
    "charge",
    "uhf",
    "options",
    "total_energy_Eh",
    "homo_lumo_gap_eV",
    "wbo_sha256",
    "wbo_pairs",
)
INDEXES = {
    "excluded": "evidence/tables/excluded-records.csv",
    "inferred": "evidence/tables/inferred-assignments.csv",
}
SUPPLEMENTAL = "evidence/gxtb/supplemental.zip"
SUPPLEMENTAL_SHA256 = "6ceeb7a988218f5c654debca2502a83d1f175938782496e8601c84d944ae02da"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def compact(obj):
    return json.dumps(obj, separators=(",", ":"), sort_keys=True)


def solve(row, atoms, source):
    hit = screen(row, atoms, source)
    if hit:
        status, reason, detail = hit
        row.update(status=status, reason=reason, detail=detail)
        return None
    if not source or source["smiles_csd_api"] in MISSING:
        raise Pending("missing_source")
    run = min(
        row["gxtb"], default=None, key=lambda r: (r["cohort"] != "main", r["cohort"])
    )
    values = {pair(i, j): v for i, j, v in run["wbo_pairs"]} if run else {}
    orders, limits, fit = reconstruct(source, atoms, row["charge"], values)
    orders, limits, fit, assignment = review_direct(
        row["id"], source, atoms, row["charge"], values, orders, limits, fit
    )
    if assignment:
        row["assignment"] = assignment
    block = mol_block(row["id"], atoms, orders, limits)
    graph_hash = digest(block.encode())
    row.update(
        status="retained",
        benchmark=True,
        graph_source=GRAPH_SOURCE,
        graph_sha256=graph_hash,
        wbo_analysis={"cohort": run["cohort"] if run else None},
        constraints=limits,
        wbo_optimization=fit,
    )
    return block, run["wbo_sha256"] if run else ""


def export(row, block, wbo_hash):
    props = {
        "CASE_ID": row["id"],
        "GRAPH_SOURCE": row["graph_source"],
        "WBO_SHA256": wbo_hash,
        "INPUT_CHARGE": row["charge"],
        "INPUT_MULTIPLICITY": row["multiplicity"],
        "XYZ_SHA256": row["xyz_sha256"],
        "GRAPH_SHA256": row["graph_sha256"],
        "UPSTREAM_SMILES": row["original_smiles"],
    }
    if sites := row["constraints"].get("paired_carbenes"):
        require(row["multiplicity"] == 1, f"{row['id']}: expected a singlet input")
        props["PAIRED_CARBENES"] = compact(sites)
    if "assignment" in row:
        props["INFERRED_ASSIGNMENT"] = compact(row["assignment"])
    return block + "".join(f">  <{k}>\n{v}\n\n" for k, v in props.items()) + "$$$$\n"


def infer_record(row, atoms, source, reason, detail):
    run = min(row["gxtb"], key=lambda g: (g["cohort"] != "main", g["cohort"]))
    values = {pair(i, j): w for i, j, w in run["wbo_pairs"]}
    orders, limits, report, assignment = complete(
        atoms, source, row["charge"], values, reason, detail, case=row["id"]
    )
    block = mol_block(row["id"], atoms, orders, limits)
    row.update(
        status="retained",
        benchmark=True,
        graph_source=GRAPH_SOURCE if limits["source_to_xyz"] else XYZ_SOURCE,
        graph_sha256=digest(block.encode()),
        wbo_analysis={"cohort": run["cohort"]},
        constraints=limits,
        wbo_optimization=report,
        assignment=assignment,
    )
    return block, run["wbo_sha256"]


@cache
def supplemental(path):
    with ZipFile(path) as archive:
        return json.loads(archive.read("runs.json"))


@cache
def load_tables(csd_csv, upstream_csv, log_index, spin):
    csd: dict = {}
    with csd_csv.open(encoding="utf-8-sig", newline="") as f:
        for n, r in enumerate(csv.DictReader(f), 2):
            key = r["IDs"]
            require(key not in csd, f"Duplicate CSD ID {key}")
            csd[key] = (
                n,
                {k: r[k] for k in ("smiles_csd_api", "formula_heaviest_fragment")},
            )
    with upstream_csv.open(encoding="utf-8-sig", newline="") as f:
        labels = {
            r["id"]: (int(float(r["charge"])), r["smiles"]) for r in csv.DictReader(f)
        }
    logs = read_log_index(log_index)
    require(logs.keys() <= labels.keys(), "Unknown input ID in original log index")
    observations = json.loads(spin.read_bytes())
    return csd, labels, logs, observations


def tables(args):
    return load_tables(args.csd_csv, args.upstream_csv, args.log_index, args.spin)


def build_part(job):
    args, part = job
    csd, labels, logs, spin = tables(args)
    extra = supplemental(args.supplemental)
    root = args.output
    index: list[tuple] = []
    part["targets"] = 0
    with (
        rdBase.BlockLogs(),
        ZipFile(args.upstream_xyz) as archive,
        (args.root / part["metadata"]).open() as inputs,
        (root / part["metadata"]).open("w") as meta,
        (root / part["xyz"]).open("wb") as xyz,
        (root / part["sdf"]).open("w") as sdf,
    ):
        for raw in map(json.loads, inputs):
            case = raw["id"]
            charge, smiles = labels[case]
            coords = archive.read(f"xyz/{case}.xyz")
            count, comment, body = coords.split(b"\n", 2)
            atoms = [line.split() for line in body.decode().splitlines()]
            require(not comment and len(atoms) == int(count), case)
            xyz.write(
                count + f"\nid={case} charge={charge} multiplicity=1\n".encode() + body
            )
            runs = [
                {k: g[k] for k in RUN_KEYS}
                for g in raw["gxtb"]
                if g["cohort"] != "supplemental"
            ]
            row = {
                "id": case,
                "charge": charge,
                "multiplicity": 1,
                "xyz_sha256": digest(coords),
                "gxtb": runs,
                "benchmark": False,
            }
            for run in runs:
                check_run(row, run)
            check_log_runs(row, logs.get(case, {}))
            if case in spin:
                row["primary_spin"] = spin[case]
            n, source = csd.get(case, (0, None))
            row["csd_input"] = (
                None
                if source is None
                else {
                    "row": n,
                    "field": "smiles_csd_api",
                    "sha256": digest(source["smiles_csd_api"].encode()),
                    "formula": source["formula_heaviest_fragment"],
                }
            )
            try:
                result = solve(row, atoms, source)
            except Pending as exc:
                row.update(status="pending", reason=exc.reason, detail=exc.detail)
                result = None
            # Preserve raw observations even for excluded XYZ inputs.
            if case in extra:
                require(not runs, f"{case}: duplicate supplemental calculation")
                check_run(row, extra[case])
                runs.append(extra[case])
            if result is None and row["status"] == "pending":
                try:
                    result = infer_record(
                        row, atoms, source, row.pop("reason"), row.pop("detail")
                    )
                except ValueError as exc:
                    raise ValueError(f"{case}: {exc}") from exc
            if "assignment" in row:
                index.append(
                    (
                        "inferred",
                        case,
                        row["assignment"]["reason"],
                        row["graph_source"],
                        compact(row["assignment"]),
                        part["xyz"],
                        part["metadata"],
                    )
                )
            # Only expose the upstream comparison label after assignment is complete.
            row["original_smiles"] = smiles
            if result:
                part["targets"] += 1
                sdf.write(export(row, *result))
            else:
                index.append(
                    (
                        row["status"],
                        case,
                        row["reason"],
                        compact(row["detail"]),
                        part["xyz"],
                        part["metadata"],
                    )
                )
            meta.write(compact(row) + "\n")
    require(
        part["inputs"]
        == sum(record[0] == "excluded" for record in index) + part["targets"],
        part["metadata"],
    )
    return part, index


def copy_log_inputs(root, output, manifest, log_index=None):
    """Copy the original log index and shards under their release paths."""
    for name in (LOG_INDEX, *log_archives(manifest["parts"])):
        source = log_index if name == LOG_INDEX and log_index else root / name
        require(
            file_digest(source) == manifest["sha256"].get(name),
            f"Unexpected SHA-256 for {source}",
        )
        shutil.copyfile(source, output / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=ROOT, help="Raw WBO records and manifest"
    )
    for key in ("output", "upstream-csv", "upstream-xyz", "csd-csv"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument(
        "--log-index",
        type=Path,
        help=f"Override the original index at ROOT/{LOG_INDEX}",
    )
    parser.add_argument(
        "--spin",
        type=Path,
        required=True,
        help="Newly extracted primary_spin observations by ID",
    )
    parser.add_argument("--supplemental", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    args.supplemental = args.supplemental or args.root / SUPPLEMENTAL
    root = args.output
    if root.exists() and any(root.iterdir()):
        parser.error("Use an empty output directory")
    src = json.loads((args.root / "manifest.json").read_bytes())
    m = {k: src[k] for k in SOURCE_KEYS}
    for path, sha in [
        (args.csd_csv, CSD_SHA256),
        (args.supplemental, SUPPLEMENTAL_SHA256),
        (args.spin, "f901416270aa72194708099436dbd390fa3a897871dead95210283d32eb21ea4"),
        (args.upstream_csv, m["source_csv_sha256"]),
        (args.upstream_xyz, m["source_xyz_zip_sha256"]),
    ]:
        require(file_digest(path) == sha, f"Unexpected SHA-256 for {path}")
    count = len(supplemental(args.supplemental))
    for key in ("gxtb_cases", "gxtb_runs"):
        m[key] += count - src.get("supplemental_runs", 0)
    m.update(
        layout_version=9,
        supplemental_runs=count,
        csd_sha256=CSD_SHA256,
        spin_sha256=file_digest(args.spin),
    )
    for directory in ("data", "evidence/inputs", "evidence/tables", "evidence/gxtb"):
        (root / directory).mkdir(parents=True, exist_ok=True)
    copy_log_inputs(args.root, root, src, args.log_index)
    args.log_index = root / LOG_INDEX
    shutil.copyfile(args.supplemental, root / SUPPLEMENTAL)
    jobs = [
        (args, {k: p[k] for k in ("xyz", "metadata", "sdf", "first", "last", "inputs")})
        for p in src["parts"]
    ]
    tables(args)  # Share read-only input tables on platforms with fork.
    with mp.Pool(args.jobs) as pool:
        results = pool.map(build_part, jobs, chunksize=1)
    m["parts"] = [part for part, _ in results]
    m["targets"] = sum(p["targets"] for p in m["parts"])
    xyz_only = sum(
        row[0] == "inferred" and row[3] == XYZ_SOURCE
        for _, items in results
        for row in items
    )
    m["graph_sources"] = {GRAPH_SOURCE: m["targets"] - xyz_only, XYZ_SOURCE: xyz_only}
    for status, path in INDEXES.items():
        counts: Counter[str] = Counter()
        with (root / path).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                ["id", "reason", "graph_source", "assignment", "xyz", "metadata"]
                if status == "inferred"
                else ["id", "reason", "detail", "xyz", "metadata"]
            )
            for _, items in results:
                for state, *fields in items:
                    if state == status:
                        counts[fields[1]] += 1
                        writer.writerow(fields)
        m["inference_reasons" if status == "inferred" else "exclusions"] = dict(
            sorted(counts.items())
        )
    m.update(
        pending=0, pending_reasons={}, inferred=sum(m["inference_reasons"].values())
    )
    m["sha256"] = {
        str(p.relative_to(root)): file_digest(p)
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }
    (root / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
    print({k: m[k] for k in ("targets", "inferred", "inference_reasons", "exclusions")})


if __name__ == "__main__":
    main()
