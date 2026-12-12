"""Verify archived raw coordinates and g-xTB outputs."""

import csv
import hashlib
from itertools import islice

LOG_INDEX = "evidence/gxtb/index.csv"


def log_archives(parts) -> list[str]:
    """Each original log archive covers five consecutive input parts."""
    return [
        f"evidence/gxtb/logs-{i + 1:02}-{min(i + 5, len(parts)):02}.tar.xz"
        for i in range(0, len(parts), 5)
    ]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_xyz(stream, row, archive):
    case = row["id"]
    count = stream.readline()
    comment = stream.readline().decode().strip()
    expected = f"id={case} charge={row['charge']} multiplicity={row['multiplicity']}"
    require(comment == expected, f"{case}: XYZ header differs from metadata")
    atoms = list(islice(stream, int(count)))
    require(len(atoms) == int(count), f"{case}: incomplete XYZ")
    original = count + b"\n" + b"".join(atoms)
    require(
        hashlib.sha256(original).hexdigest() == row["xyz_sha256"], f"{case}: XYZ digest"
    )
    if archive is not None:
        require(
            archive.read(f"xyz/{case}.xyz") == original, f"{case}: upstream XYZ differs"
        )
    return atoms


def check_run(row, run):
    case = row["id"]
    require(
        run["status"] == "converged"
        and run["charge"] == row["charge"]
        and run["uhf"] == row["multiplicity"] - 1,
        f"{case}: archived single-point state",
    )
    # The pinned Fortran build prints the archived WBO range with 15 significant
    # digits. Keeping row order and trailing spaces reproduces the original file.
    lines = []
    for i, j, value in run["wbo_pairs"]:
        decimals = 15 if value < 1 else 14
        lines.append(f"{i:12d}{j:12d}{value:19.{decimals}f}     \n")
    digest = hashlib.sha256("".join(lines).encode("ascii")).hexdigest()
    require(digest == run["wbo_sha256"], f"{case}: {run['cohort']} raw WBO digest")


def read_log_index(path):
    """Group original runs by ID and cohort without collapsing duplicate rows."""
    logs: dict[str, dict[str, tuple[str, str]]] = {}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        require(
            {"id", "cohort", "xyz_sha256", "wbo_sha256"}
            <= set(reader.fieldnames or ()),
            f"{path}: missing log index columns",
        )
        for entry in reader:
            case, cohort = entry["id"], entry["cohort"]
            require(
                case and cohort and cohort != "supplemental",
                f"{path}: invalid original run at line {reader.line_num}",
            )
            runs = logs.setdefault(case, {})
            require(cohort not in runs, f"{case}: duplicate log index cohort {cohort}")
            runs[cohort] = (entry["xyz_sha256"], entry["wbo_sha256"])
    return logs


def check_log_runs(row, expected):
    """Match all original calculations for a case to its indexed digests."""
    case = row["id"]
    actual = {}
    for run in row["gxtb"]:
        cohort = run["cohort"]
        if cohort == "supplemental":
            continue
        require(cohort not in actual, f"{case}: duplicate calculation cohort {cohort}")
        actual[cohort] = (row["xyz_sha256"], run["wbo_sha256"])
    require(actual == expected, f"{case} differs from log index")
