"""Rebuild the spin observations directly from published archives.

Run python scripts/spin_inputs.py RAW RAW/spin.json. In RAW place the
upstream tmQMg_properties_and_targets.csv and tmQMg_xyz.zip, together with:

* Supplementary_dataset.tar.gz, Ground_state_spin_dataset.tar.gz,
  property_1838.txt and property_2063.txt from
  https://doi.org/10.24435/materialscloud:jx-a5
* data.tar.gz from https://doi.org/10.24435/materialscloud:pv-nj

All file digests below are SHA-256. No tar member is extracted to disk.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import tarfile
from collections import Counter
from pathlib import Path
from typing import NamedTuple
from zipfile import ZipFile


class Source(NamedTuple):
    doi: str
    archive: str
    archive_sha256: str
    directory: str
    table: str
    table_sha256: str


SOURCES = {
    "TM-GSspin-1838": Source(
        "10.24435/materialscloud:jx-a5",
        "Supplementary_dataset.tar.gz",
        "75186cec74481afc30f47e0d7e6b2cea3d6cd4b57dc5401bbf6660cb626a6dd2",
        "Supplementary_dataset",
        "property_1838.txt",
        "da7cc9f5604cc32d4e7cd2bfeeba26a318e64600c24550bb9e48000dfdfc16c5",
    ),
    "TM-GSspin-2063": Source(
        "10.24435/materialscloud:jx-a5",
        "Ground_state_spin_dataset.tar.gz",
        "7859bdd1cacc8188de630596d18a63cf233f238620afb13716c5ad3d5c3f6835",
        "Ground_state_spin_dataset",
        "property_2063.txt",
        "8d28e8ec0b7b255f499341fead46e8856e50acf60d5f03e5cf13ba7486b910ba",
    ),
    "TM-GSspinPlus": Source(
        "10.24435/materialscloud:pv-nj",
        "data.tar.gz",
        "d15157a84d3642f4737ae05e2e5dd75180fb07a7903a508012c21d6c9a6c7210",
        "data/TM-GSspinPlus/0-xyz",
        "data/TM-GSspinPlus/TM-GSspinPlus_property.csv",
        "79043701377157358428136188a3d1232d981e40d17bd4ce170a4c22a626e58f",
    ),
}


def _check(path: Path, expected: str) -> None:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1 << 20):
            digest.update(chunk)
    if digest.hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path.name}")


def _published(root: Path, source: Source) -> tuple[list[dict], dict[str, bytes]]:
    path = root / source.archive
    _check(path, source.archive_sha256)
    geometries = {}
    # The Plus table is inside its tarball, the two other tables are standalone.
    table = b"" if "/" in source.table else (root / source.table).read_bytes()
    with tarfile.open(path, mode="r|gz") as archive:
        for member in archive:
            if not member.isfile() or not (
                member.name == source.table
                or (
                    member.name.startswith(source.directory + "/")
                    and member.name.endswith(".xyz")
                )
            ):
                continue
            data = archive.extractfile(member)
            if data is None:
                raise ValueError(member.name)
            if member.name == source.table:
                table = data.read()
            else:
                geometries[member.name] = data.read()
    if hashlib.sha256(table).hexdigest() != source.table_sha256:
        raise ValueError(f"Unexpected SHA-256 for {source.table}")
    sep = "," if source.table.endswith(".csv") else "\t"
    return list(csv.DictReader(io.StringIO(table.decode()), delimiter=sep)), geometries


def _inventory(xyz: bytes) -> tuple[Counter[str], dict[str, int]]:
    """Permutation-invariant inventory of H counts by nearest heavy element.

    Equal histograms support matching a refcode across differing coordinates.
    They cannot prove site-by-site identity or a specific electronic state.
    """
    size, _, *lines = xyz.decode().splitlines()
    atoms = [line.split()[:4] for line in lines if line.strip()]
    if len(atoms) != int(size):
        raise ValueError("XYZ atom count mismatch")
    symbols = [a[0] for a in atoms]
    xyzs = [tuple(map(float, a[1:])) for a in atoms]
    heavy = [i for i, s in enumerate(symbols) if s != "H"]
    nh: Counter[int] = Counter()
    for i, s in enumerate(symbols):
        if s == "H":
            _, nearest = min((math.dist(xyzs[i], xyzs[j]), j) for j in heavy)
            nh[nearest] += 1
    return Counter(symbols), dict(Counter(f"{symbols[j]}:{nh[j]}" for j in heavy))


def rebuild(root: Path) -> dict[str, dict]:
    csv_path = root / "tmQMg_properties_and_targets.csv"
    zip_path = root / "tmQMg_xyz.zip"
    _check(csv_path, "3920c1c8f4ec81bc8e44b8d0256a7da1e36c8805c3c0adfd47e50c46e633f473")
    _check(zip_path, "e0d15a70bcba294717cd9f9792e7fac99ef0c5c61c3a6e08dcc8a8643f53660a")
    with csv_path.open(encoding="utf-8", newline="") as stream:
        charges = {r["id"]: int(r["charge"]) for r in csv.DictReader(stream)}
    result: dict[str, dict] = {}
    with ZipFile(zip_path) as inputs:
        for name, source in SOURCES.items():
            table, geometries = _published(root, source)
            for record in table:
                case = record["refcode"]
                charge = int(record["total_charge"])
                if charges.get(case) != charge:
                    continue
                multiplicity = int(
                    record.get("spin_multiplicity") or record["multiplicity"]
                )
                member = f"{source.directory}/{case}.xyz"
                raw = geometries[member]
                if raw.splitlines()[1].split() != [
                    str(charge).encode(),
                    str(multiplicity).encode(),
                ]:
                    raise ValueError(f"Spin table and XYZ disagree for {member}")
                xyz = inputs.read(f"xyz/{case}.xyz")
                elements, ref_h = _inventory(raw)
                input_elements, xyz_h = _inventory(xyz)
                if elements != input_elements:
                    continue
                result.setdefault(case, {"records": []})["records"].append(
                    {
                        "source": name,
                        "data_doi": source.doi,
                        "archive_member": member,
                        "archive_sha256": source.archive_sha256,
                        "table_sha256": source.table_sha256,
                        "source_xyz_sha256": hashlib.sha256(raw).hexdigest(),
                        "input_xyz_sha256": hashlib.sha256(xyz).hexdigest(),
                        "source_h_histogram": ref_h,
                        "input_h_histogram": xyz_h,
                        "refcode": case,
                        "total_charge": charge,
                        "multiplicity": multiplicity,
                    }
                )
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    records = rebuild(args.raw)
    args.output.write_text(
        json.dumps(records, sort_keys=True, separators=(",", ":")) + "\n",
        encoding="utf-8",
    )
    print(
        f"{len(records)} refcodes, {sum(len(v['records']) for v in records.values())} observations"
    )


if __name__ == "__main__":
    main()
