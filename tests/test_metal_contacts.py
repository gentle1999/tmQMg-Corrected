"""Exercise the metal-contact table without reading the released dataset."""

import hashlib
import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    from metal_contacts import OUTPUT, contacts, write_table


BLOCK = b"""TEST
  fixture

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 8 8 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 CHG=-1
M  V30 2 Fe 0 0 0 0
M  V30 3 C 0 0 0 0 CHG=1
M  V30 4 C 0 0 0 0
M  V30 5 O 0 0 0 0
M  V30 6 C 0 0 0 0
M  V30 7 C 0 0 0 0
M  V30 8 C 0 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 9 1 2
M  V30 2 9 3 2
M  V30 3 9 4 2
M  V30 4 1 5 2
M  V30 5 2 2 6
M  V30 6 3 7 2
M  V30 7 1 2 8
M  V30 8 1 8 5
M  V30 END BOND
M  V30 END CTAB
M  END
"""
ROW = {
    "id": "TEST",
    "status": "retained",
    "benchmark": True,
    "constraints": {
        "metal": 2,
        "donors": [1, 3, 4],
        "charges": [-1, 0, 1, 0, 0, 0, 0, 0],
    },
    "graph_source": "CSD smiles_csd_api",
    "graph_sha256": hashlib.sha256(BLOCK).hexdigest(),
    "wbo_analysis": {"cohort": None},
    "gxtb": [],
    "charge": 0,
    "multiplicity": 1,
    "xyz_sha256": "0" * 64,
    "original_smiles": "",
}


class MetalContactTests(unittest.TestCase):
    def test_table_counts_contacts_and_skips_excluded_rows(self):
        props = {
            "CASE_ID": "TEST",
            "GRAPH_SOURCE": ROW["graph_source"],
            "WBO_SHA256": "",
            "INPUT_CHARGE": "0",
            "INPUT_MULTIPLICITY": "1",
            "XYZ_SHA256": ROW["xyz_sha256"],
            "GRAPH_SHA256": ROW["graph_sha256"],
            "UPSTREAM_SMILES": "",
        }
        fields = "".join(f">  <{key}>\n{value}\n\n" for key, value in props.items())
        excluded = {"id": "SKIP", "status": "excluded", "benchmark": False}
        part = {"sdf": "test.sdf", "metadata": "test.jsonl", "targets": 1}
        with TemporaryDirectory() as path:
            root = Path(path)
            (root / "manifest.json").write_text(
                json.dumps({"parts": [part], "targets": 1}), encoding="utf-8"
            )
            (root / "test.sdf").write_bytes(BLOCK + fields.encode() + b"$$$$\n")
            (root / "test.jsonl").write_text(
                json.dumps(excluded) + "\n" + json.dumps(ROW) + "\n", encoding="utf-8"
            )
            self.assertEqual(write_table(root)["total"], 7)
            self.assertEqual(
                (root / OUTPUT).read_bytes(),
                b"metal,ligand_element,single,double,triple,directed_negative,"
                b"directed_neutral,directed_positive,total\n"
                b"Fe,C,1,1,1,1,1,1,6\nFe,O,1,0,0,0,0,0,1\n",
            )

    def test_invalid_contacts_are_rejected(self):
        for old, new, error in (
            (b"1 9 1 2", b"1 9 2 1", "donor to metal"),
            (b"8 1 8 5", b"8 9 8 5", "donor to metal"),
            (b"4 1 5 2", b"4 4 5 2", "unsupported metal bond"),
            (b"4 1 5 2", b"4 1 1 2", "duplicate metal contact"),
            (b"CHG=-1", b"CHG=1", "inconsistent SDF charges"),
            (b"1 9 1 2", b"1 1 1 2", "inconsistent donor list"),
        ):
            with self.subTest(new=new), self.assertRaisesRegex(ValueError, error):
                contacts(ROW, BLOCK.replace(old, new).splitlines(keepends=True))


if __name__ == "__main__":
    unittest.main()
