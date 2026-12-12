"""Build the complete g-xTB log ZIP and its CSV index from the checkout."""

import argparse
import csv
import hashlib
import io
import json
import re
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from dataset import ROOT
from raw import LOG_INDEX, file_digest, log_archives, require

STEM = "tmqmg-corrected-gxtb-logs"
SUPPLEMENTAL = "evidence/gxtb/supplemental.zip"
FIELDS = (
    "id",
    "cohort",
    "log_path",
    "log_sha256",
    "source_shard",
    "xyz_sha256",
    "wbo_sha256",
)


def verified(root, manifest, name):
    path = root / name
    require(file_digest(path) == manifest["sha256"][name], f"{name}: SHA-256")
    return path


def release_runs(root, manifest):
    """Read expected observations independently of the two log indexes."""
    expected = {}
    for part in manifest["parts"]:
        with verified(root, manifest, part["metadata"]).open() as stream:
            for row in map(json.loads, stream):
                for run in row["gxtb"]:
                    key = (row["id"], run["cohort"])
                    require(
                        key not in expected
                        and run["status"] == "converged"
                        and run["charge"] == row["charge"]
                        and run["uhf"] == row["multiplicity"] - 1,
                        f"Unexpected calculation: {key}",
                    )
                    expected[key] = (
                        row["xyz_sha256"],
                        run["wbo_sha256"],
                        run["options"],
                        run["total_energy_Eh"],
                        run["homo_lumo_gap_eV"],
                    )
    require(
        len(expected) == manifest["gxtb_runs"]
        and len({case for case, _ in expected}) == manifest["gxtb_cases"],
        "Run inventory differs from the manifest",
    )
    return expected


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check_log(case, log):
    command = re.search(rb"program call\s+: [^\r\n]*? (\S+\.xyz) (--gxtb[^\r\n]+)", log)
    energy = re.search(rb"\| TOTAL ENERGY\s+([-\d.]+) Eh", log)
    gap = re.search(rb":: HOMO-LUMO gap\s+([-\d.]+) eV", log)
    if not (command and energy and gap and b"normal termination of xtb" in log):
        raise ValueError(f"{case}: incomplete original log")
    if Path(command[1].decode()).name != f"{case}.xyz":
        raise ValueError(f"{case}: different XYZ filename in log")
    return command[2].decode().strip(), float(energy[1]), float(gap[1])


def add(archive, name, content):
    entry = ZipInfo(name)  # Fixed timestamp for reproducible archives.
    archive.writestr(entry, content, compress_type=ZIP_DEFLATED, compresslevel=6)


def log_index(stream, *, supplemental):
    rows = {}
    reader = csv.DictReader(stream)
    require(tuple(reader.fieldnames or ()) == FIELDS, "Unexpected log index columns")
    for row in reader:
        case, cohort = row["id"], row["cohort"]
        name = row["log_path"]
        require(
            (cohort == "supplemental") == supplemental
            and re.fullmatch(r"[A-Z0-9]+", case)
            and re.fullmatch(r"[a-z_]+", cohort)
            and name == f"logs/{cohort}/{case}.log"
            and name not in rows,
            f"Duplicate or invalid log path: {name}",
        )
        rows[name] = row
    return rows


def archived_logs(root, manifest):
    """Stream logs in part order. Never extract archive members to disk."""
    with verified(root, manifest, LOG_INDEX).open(newline="") as stream:
        rows = log_index(stream, supplemental=False)
    parts = manifest["parts"]
    for i, name in enumerate(log_archives(parts)):
        first, last = (
            parts[5 * i]["first"],
            parts[min(5 * i + 4, len(parts) - 1)]["last"],
        )
        with tarfile.open(verified(root, manifest, name), "r:xz") as tar:
            for member in tar:
                entry = rows.pop(member.name, None)
                require(
                    entry is not None
                    and first <= entry["id"] <= last
                    and member.isfile(),
                    f"{name}: unexpected log {member.name}",
                )
                stream = tar.extractfile(member)
                if stream is None:
                    raise ValueError(f"Unreadable log: {member.name}")
                with stream:
                    yield entry, stream.read()
    require(not rows, f"Missing {len(rows)} original logs")

    with ZipFile(verified(root, manifest, SUPPLEMENTAL)) as extra:
        rows = log_index(
            io.StringIO(extra.read("index.csv").decode()), supplemental=True
        )
        require(
            len(rows) == manifest["supplemental_runs"], "Supplemental count differs"
        )
        for name, entry in sorted(rows.items()):
            yield entry, extra.read(name)


def write_bundle(root, directory, manifest):
    """Write both release assets to a private staging directory."""
    expected = release_runs(root, manifest)
    zip_path = directory / (STEM + ".zip")
    index_path = directory / (STEM + "-index.csv")
    index = []
    with ZipFile(zip_path, "w") as archive:
        for entry, log in archived_logs(root, manifest):
            key = (entry["id"], entry["cohort"])
            require(sha(log) == entry["log_sha256"], f"{key}: log SHA-256")
            observed = (
                entry["xyz_sha256"],
                entry["wbo_sha256"],
                *check_log(key[0], log),
            )
            require(
                expected.pop(key, None) == observed,
                f"{key}: log differs from calculation",
            )
            add(archive, entry["log_path"], log)
            index.append(tuple(entry[field] for field in FIELDS))
        require(not expected, f"Missing {len(expected)} calculations")
        with index_path.open("w", newline="", encoding="utf-8") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(sorted(index))
        add(archive, "index.csv", index_path.read_bytes())
        add(archive, "VERSION", (manifest["version"] + "\n").encode())

    with ZipFile(zip_path) as archive:
        require(
            archive.read("index.csv") == index_path.read_bytes()
            and archive.read("VERSION").decode().strip() == manifest["version"]
            and len(archive.infolist()) == len(index) + 2,
            "Packaged log inventory differs",
        )
        for _, _, path, digest, *_ in index:
            require(sha(archive.read(path)) == digest, f"{path}: ZIP readback failed")
    return zip_path, index_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    manifest = json.loads((args.root / "manifest.json").read_bytes())
    dest = args.output_dir or args.root / "dist"
    dest.mkdir(parents=True, exist_ok=True)
    target = dest / STEM
    if target.exists():
        parser.error(f"Bundle already exists at {target}. Choose a fresh --output-dir.")
    with TemporaryDirectory(dir=dest) as tmp:
        bundle = Path(tmp)
        paths = write_bundle(args.root, bundle, manifest)
        (bundle / "SHA256SUMS").write_text(
            "".join(f"{file_digest(p)}  {p.name}\n" for p in paths)
        )
        bundle.rename(target)
    print(f"{target}: {manifest['gxtb_runs']:,} verified logs")


if __name__ == "__main__":
    main()
