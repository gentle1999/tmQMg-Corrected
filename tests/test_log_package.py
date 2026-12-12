"""Offline release assets must cover the original and supplemental calculations."""

import csv
import io
import json
import sys
import tarfile
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    from package_gxtb_logs import FIELDS, SUPPLEMENTAL, sha, write_bundle
    from raw import LOG_INDEX, file_digest, log_archives


class LogPackageTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.logs = self.root / "evidence/gxtb"
        self.logs.mkdir(parents=True)
        self.parts = [{"first": "AAA", "last": "BBB", "metadata": "inputs.jsonl"}]
        self.archive = self.root / log_archives(self.parts)[0]
        self.output = self.root / "release"
        self.output.mkdir()
        self.metadata = self.root / "inputs.jsonl"
        self.index = self.root / LOG_INDEX
        self.extra = self.root / SUPPLEMENTAL
        original = self.run_record("AAA", "main")
        supplemental = self.run_record("BBB", "supplemental")
        self.metadata.write_text(
            json.dumps(original) + "\n" + json.dumps(supplemental) + "\n"
        )
        path, log, index = self.log_and_index(original)
        self.index.write_text(index)
        with tarfile.open(self.archive, "w:xz") as tar:
            member = tarfile.TarInfo(path)
            member.size = len(log)
            tar.addfile(member, io.BytesIO(log))
        path, log, index = self.log_and_index(supplemental)
        with ZipFile(self.extra, "w") as archive:
            archive.writestr(path, log)
            archive.writestr("index.csv", index)
        self.manifest = {
            "version": "test",
            "parts": self.parts,
            "gxtb_cases": 2,
            "gxtb_runs": 2,
            "supplemental_runs": 1,
            "sha256": {
                str(p.relative_to(self.root)): file_digest(p)
                for p in (self.metadata, self.archive, self.index, self.extra)
            },
        }

    @staticmethod
    def run_record(case, cohort):
        return {
            "id": case,
            "charge": 0,
            "multiplicity": 1,
            "xyz_sha256": "xyz",
            "gxtb": [
                {
                    "cohort": cohort,
                    "status": "converged",
                    "charge": 0,
                    "uhf": 0,
                    "wbo_sha256": "wbo",
                    "options": "--gxtb --chrg 0",
                    "total_energy_Eh": -1.0,
                    "homo_lumo_gap_eV": 2.5,
                }
            ],
        }

    @staticmethod
    def log_and_index(row):
        case = row["id"]
        cohort = row["gxtb"][0]["cohort"]
        path = f"logs/{cohort}/{case}.log"
        log = (
            f"program call : xtb {case}.xyz --gxtb --chrg 0\n"
            "| TOTAL ENERGY -1.0 Eh\n:: HOMO-LUMO gap 2.5 eV\nnormal termination of xtb\n"
        ).encode()
        index = io.StringIO()
        writer = csv.writer(index, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerow((case, cohort, path, sha(log), "job", "xyz", "wbo"))
        return path, log, index.getvalue()

    def test_complete_archive_and_index_are_reproducible(self):
        log_zip, index = write_bundle(self.root, self.output, self.manifest)
        with ZipFile(log_zip) as archive:
            self.assertEqual(archive.read("index.csv"), index.read_bytes())
            self.assertEqual(archive.read("VERSION"), b"test\n")
            self.assertEqual(
                set(archive.namelist()),
                {
                    "index.csv",
                    "VERSION",
                    "logs/main/AAA.log",
                    "logs/supplemental/BBB.log",
                },
            )
        original = [file_digest(p) for p in (log_zip, index)]
        again = write_bundle(self.root, self.output, self.manifest)
        self.assertEqual(original, [file_digest(p) for p in again])

    def test_reject_changed_archive(self):
        self.archive.write_bytes(b"invalid")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            write_bundle(self.root, self.output, self.manifest)

    def test_reject_inconsistent_wbo_even_if_index_hash_matches(self):
        self.index.write_text(self.index.read_text().replace(",wbo\n", ",other\n"))
        self.manifest["sha256"][LOG_INDEX] = file_digest(self.index)
        with self.assertRaisesRegex(ValueError, "differs from calculation"):
            write_bundle(self.root, self.output, self.manifest)

    def test_reject_missing_original_log(self):
        with tarfile.open(self.archive, "w:xz"):
            pass
        self.manifest["sha256"][log_archives(self.parts)[0]] = file_digest(self.archive)
        with self.assertRaisesRegex(ValueError, "Missing 1 original"):
            write_bundle(self.root, self.output, self.manifest)
