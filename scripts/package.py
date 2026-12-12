"""Build the SDF archive or all release assets from a single checkout."""

import argparse
import gzip
import hashlib
import io
import json
import subprocess
import tarfile
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

from dataset import ROOT
from package_gxtb_logs import write_bundle as write_logs
from raw import file_digest, require

NOTICES = (
    "sources/DATA-LICENSE.md",
    "sources/CC-BY-4.0.txt",
    "sources/tmQMg-LICENSE.txt",
    "sources/xyz2mol_tm-LICENSE.txt",
)


def add(archive, path, content):
    entry = tarfile.TarInfo(path)
    entry.size = len(content)
    archive.addfile(entry, io.BytesIO(content))


def build_sdf(manifest, output):
    output.parent.mkdir(exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        with (
            temporary.open("wb") as raw,
            gzip.GzipFile(
                filename="", fileobj=raw, mode="wb", compresslevel=6, mtime=0
            ) as compressed,
            tarfile.open(fileobj=compressed, mode="w|") as archive,
        ):
            sums = []
            for part in manifest["parts"]:
                name = part["sdf"]
                content = (ROOT / name).read_bytes()
                digest = hashlib.sha256(content).hexdigest()
                if digest != manifest["sha256"][name]:
                    raise ValueError(f"Unexpected SHA-256 for {name}")
                add(archive, name, content)
                sums.append(f"{digest}  {name}\n")
            add(archive, "SHA256SUMS", "".join(sums).encode())
            add(archive, "VERSION", (manifest["version"] + "\n").encode())
            for name in NOTICES:
                add(archive, name, (ROOT / name).read_bytes())
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


def tagged_commit(manifest, tag):
    """Ensure a checkout and its source snapshot contain the same inputs."""
    git = ["git", "-C", str(ROOT)]
    commit = subprocess.check_output(
        [*git, "rev-parse", f"refs/tags/{tag}^{{commit}}"], text=True
    ).strip()
    head = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    require(head == commit, f"HEAD must match {tag}")
    subprocess.run([*git, "diff", "--quiet", commit, "--"], check=True)
    tracked = subprocess.check_output(
        [*git, "ls-tree", "-r", "-z", "--name-only", commit], text=True
    ).split("\0")
    needed = {"manifest.json", "README.md", *NOTICES, *manifest["sha256"]}
    missing = needed.difference(tracked)
    require(not missing, f"Files missing from {tag}: {sorted(missing)}")
    return commit


def build_bundle(manifest):
    version = manifest["version"]
    stem = f"tmqmg-corrected-{version}"
    tag = f"v{version}"
    commit = tagged_commit(manifest, tag)
    target = ROOT / "dist" / stem
    target.parent.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as tmp:
        bundle = Path(tmp) / stem
        bundle.mkdir()
        snapshot = bundle / f"{stem}-snapshot.tar.gz"
        subprocess.run(
            [
                "git",
                "-C",
                str(ROOT),
                "archive",
                "--format=tar.gz",
                f"--prefix={stem}/",
                "-o",
                str(snapshot),
                commit,
            ],
            check=True,
        )
        structure_file = bundle / f"{stem}-sdf.tar.gz"
        build_sdf(manifest, structure_file)
        logs, index = write_logs(ROOT, bundle, manifest)
        (bundle / "README.md").write_text(
            "# tmQMg-Corrected\n\n"
            f"- [Reference structures]({structure_file.name}) include "
            f"{manifest['targets']:,} V3000 records with explicit hydrogens.\n"
            f"- [Repository snapshot]({snapshot.name}) includes the data, documentation, "
            "calculation archives and reproduction scripts.\n"
            f"- [g-xTB log archive]({logs.name}) contains all {manifest['gxtb_runs']:,} "
            f"calculation logs. Find each log by ID and cohort in the [index]({index.name}).\n\n"
            "Run `sha256sum -c SHA256SUMS` in the download directory to verify the files.\n"
            "After extracting the snapshot, run `python3 scripts/validate.py` at its root.\n\n"
            f"Git tag `{tag}`, commit `{commit}`.\n"
        )
        sums = "".join(
            f"{file_digest(p)}  {p.name}\n" for p in sorted(bundle.iterdir())
        )
        (bundle / "SHA256SUMS").write_text(sums)
        if target.exists():
            if {p.name for p in target.iterdir()} != {
                p.name for p in bundle.iterdir()
            } or any(
                file_digest(target / p.name) != file_digest(p) for p in bundle.iterdir()
            ):
                raise ValueError(f"Existing version bundle differs: {target}")
        else:
            bundle.rename(target)
    print(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bundle",
        action="store_true",
        help="assemble the tagged snapshot, SDF, original logs and index",
    )
    manifest = json.loads((ROOT / "manifest.json").read_bytes())
    args = parser.parse_args()
    if args.bundle:
        build_bundle(manifest)
    else:
        output = ROOT / "dist/tmqmg-corrected.tar.gz"
        build_sdf(manifest, output)
        print(f"{output} ({manifest['targets']:,} graphs)")


if __name__ == "__main__":
    main()
