"""Count retained SDF contacts by metal and the directly bound ligand element."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from dataset import ROOT, TM
from raw import require
from validate import NUMBERS, read_graph

OUTPUT = "evidence/tables/metal-bond-types.csv"
ORDERS = {1: "single", 2: "double", 3: "triple"}
TYPES = (*ORDERS.values(), "directed_negative", "directed_neutral", "directed_positive")


def contacts(row: dict, block: list[bytes]) -> list[tuple[str, str, str]]:
    """Classify each V3000 metal contact once, using the donor's formal charge."""
    case = row["id"]
    limits = row["constraints"]
    metal = limits["metal"]
    start = block.index(b"M  V30 BEGIN ATOM\n") + 1
    end = block.index(b"M  V30 END ATOM\n", start)
    symbols = []
    charges = []
    centers = []
    for index, line in enumerate(block[start:end], 1):
        fields = line.split()
        require(int(fields[2]) == index, f"{case}: unexpected atom index")
        if NUMBERS[fields[3]] in TM:
            centers.append(index)
        symbols.append(fields[3].decode())
        charges.append(
            next((int(v[4:]) for v in fields[8:] if v.startswith(b"CHG=")), 0)
        )
    require(centers == [metal], f"{case}: expected one matching metal center")
    require(charges == limits["charges"], f"{case}: inconsistent SDF charges")

    start = block.index(b"M  V30 BEGIN BOND\n", end) + 1
    end = block.index(b"M  V30 END BOND\n", start)
    require(
        list(map(int, block[5].split()[3:5])) == [len(symbols), end - start],
        f"{case}: inconsistent SDF atom or bond count",
    )
    result = []
    neighbors = set()
    donors = []
    for line in block[start:end]:
        order, i, j = map(int, line.split()[3:6])
        if order == 9:
            require(j == metal, f"{case}: expected donor to metal, got {i} -> {j}")
        elif metal not in (i, j):
            continue
        site = i if j == metal else j
        require(
            1 <= site <= len(symbols) and site != metal and site not in neighbors,
            f"{case}: invalid or duplicate metal contact at {site}",
        )
        neighbors.add(site)
        if order == 9:
            donors.append(site)
            charge = charges[site - 1]
            sign = "negative" if charge < 0 else "positive" if charge > 0 else "neutral"
            kind = f"directed_{sign}"
        else:
            require(order in ORDERS, f"{case}: unsupported metal bond type {order}")
            kind = ORDERS[order]
        result.append((symbols[metal - 1], symbols[site - 1], kind))
    require(sorted(donors) == limits["donors"], f"{case}: inconsistent donor list")
    return result


def summarize(root: Path) -> dict[tuple[str, str], Counter[str]]:
    """Read the SDF and JSONL in lockstep, skipping excluded inputs."""
    manifest = json.loads((root / "manifest.json").read_bytes())
    groups: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
    retained = 0
    for part in manifest["parts"]:
        before = retained
        with (
            (root / part["metadata"]).open("rb") as metadata,
            (root / part["sdf"]).open("rb") as sdf,
        ):
            for row in map(json.loads, metadata):
                require(
                    row["benchmark"] is (row["status"] == "retained"),
                    f"{row['id']}: inconsistent benchmark flag",
                )
                if not row["benchmark"]:
                    continue
                cohort = row["wbo_analysis"]["cohort"]
                run = next((r for r in row["gxtb"] if r["cohort"] == cohort), None)
                block = read_graph(sdf, row, run)
                for metal, ligand, kind in contacts(row, block):
                    groups[metal, ligand][kind] += 1
                retained += 1
            require(not sdf.read(1), f"{part['sdf']}: surplus SDF records")
        require(retained - before == part["targets"], f"{part['sdf']}: target count")
    require(retained == manifest["targets"], "Incorrect total target count")
    return groups


def write_table(root: Path) -> dict[str, int]:
    groups = summarize(root)
    path = root / OUTPUT
    path.parent.mkdir(parents=True, exist_ok=True)
    totals: Counter[str] = Counter()
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("metal", "ligand_element", *TYPES, "total"))
        for pair, counts in sorted(groups.items()):
            writer.writerow((*pair, *(counts[k] for k in TYPES), counts.total()))
            totals.update(counts)
    return {k: totals[k] for k in TYPES} | {
        "total": totals.total(),
        "pairs": len(groups),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    print(json.dumps(write_table(args.root), sort_keys=True))


if __name__ == "__main__":
    main()
