"""Exercise the original g-xTB index and the release's log archive inventory."""

import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    import validate
    from dataset import CSD_SHA256
    from raw import LOG_INDEX, check_log_runs, file_digest, log_archives, read_log_index
    from rebuild import copy_log_inputs

HEADER = "id,cohort,xyz_sha256,wbo_sha256\n"
MAIN = "TEST,main,xyz,first\n"
CONTROL = "TEST,control,xyz,second\n"


class LogInputTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.index = self.root / LOG_INDEX
        self.index.parent.mkdir(parents=True)
        self.index.write_text(HEADER + MAIN + CONTROL)

    def test_match_each_original_cohort_without_supplemental(self):
        logs = read_log_index(self.index)
        self.assertEqual(
            logs, {"TEST": {"main": ("xyz", "first"), "control": ("xyz", "second")}}
        )
        row = {"id": "TEST", "xyz_sha256": "xyz"}
        main = {"cohort": "main", "wbo_sha256": "first"}
        control = {"cohort": "control", "wbo_sha256": "second"}
        check_log_runs(row | {"gxtb": [control, main]}, logs["TEST"])
        check_log_runs(row | {"gxtb": [{"cohort": "supplemental"}]}, {})
        check_log_runs(row | {"gxtb": []}, {})
        for changed in (
            {"gxtb": [main]},
            {"gxtb": [main, control, main]},
            {"gxtb": [main, control | {"cohort": "extra"}]},
            {"gxtb": [main, control | {"wbo_sha256": "wrong"}]},
            {"gxtb": [main, control], "xyz_sha256": "wrong"},
        ):
            with (
                self.subTest(changed=changed),
                self.assertRaisesRegex(ValueError, "TEST"),
            ):
                check_log_runs(row | changed, logs["TEST"])

    def test_reject_duplicate_and_supplemental_index_rows(self):
        for extra in (
            MAIN,
            MAIN.replace("first", "wrong"),
            MAIN.replace("main", "supplemental"),
        ):
            self.index.write_text(HEADER + MAIN + extra)
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                read_log_index(self.index)

    def test_copy_default_index_override_and_all_ten_archives(self):
        parts = [{} for _ in range(50)]
        archives = log_archives(parts)
        self.assertEqual(len(archives), 10)
        self.assertEqual(archives[0], "evidence/gxtb/logs-01-05.tar.xz")
        self.assertEqual(archives[-1], "evidence/gxtb/logs-46-50.tar.xz")
        for name in archives:
            (self.root / name).write_text(name)
        hashes = {n: file_digest(self.root / n) for n in [LOG_INDEX, *archives]}
        manifest = {"parts": parts, "sha256": hashes}
        output = self.root / "output"
        (output / LOG_INDEX).parent.mkdir(parents=True)
        copy_log_inputs(self.root, output, manifest)
        self.assertEqual({n: file_digest(output / n) for n in hashes}, hashes)
        alternate = self.index.rename(self.root / "alternate.csv")
        copy_log_inputs(self.root, output, manifest, alternate)
        self.assertEqual(file_digest(output / LOG_INDEX), hashes[LOG_INDEX])
        for path in (self.root / archives[-1], alternate):
            path.write_text("changed")
            with self.subTest(path=path), self.assertRaisesRegex(ValueError, "SHA-256"):
                copy_log_inputs(self.root, output, manifest, alternate)

    def test_validate_archive_hash_and_reject_unmatched_index_ids(self):
        for name in ("data", "evidence/inputs", "evidence/tables"):
            (self.root / name).mkdir(parents=True)
        for status, name in validate.INDEX.items():
            (self.root / name).write_text(
                ",".join(validate.INDEX_FIELDS[status]) + "\n"
            )
        (self.root / validate.SUPPLEMENTAL).touch()
        manifest = {"layout_version": 9, "csd_sha256": CSD_SHA256, "parts": []}
        hashes = {
            n: file_digest(self.root / n)
            for n in (LOG_INDEX, validate.SUPPLEMENTAL, *validate.INDEX.values())
        }
        manifest["sha256"] = hashes
        with self.assertRaisesRegex(ValueError, "Unused original log index"):
            validate.validate(self.root, manifest)

        part = {
            "xyz": "evidence/inputs/tmqmg-corrected-01.xyz",
            "metadata": "evidence/inputs/tmqmg-corrected-01.jsonl",
            "sdf": "data/tmqmg-corrected-01.sdf",
        }
        manifest["parts"] = [part]
        archive = log_archives([part])[0]
        for name in (*part.values(), archive):
            path = self.root / name
            path.touch()
            hashes[name] = file_digest(path)
        validate.check_files(self.root, manifest)
        (self.root / archive).write_text("changed")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            validate.check_files(self.root, manifest)
