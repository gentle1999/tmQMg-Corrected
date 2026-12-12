# Data format and reproduction

[Dataset overview](../README.md) · [Assignment rules](methods.md) · [Results](results.md)

Use the SDF files to load the reference structures. To trace a bond to its source or find an excluded ID, use the [manifest](../manifest.json) and [input records](inputs/). All examples run from the repository root.

## Reading a record

The dataset has 50 parts, with IDs sorted across parts. Each manifest entry gives the first and last ID, counts and three paths.

| Manifest key | Contents | IDs across all parts |
| --- | --- | ---: |
| `xyz` | Atom symbols and coordinates in tmQMg order, with an ID, charge and multiplicity comment | 74,547 |
| `metadata` | One JSON object per input, in XYZ order | 74,547 |
| `sdf` | One V3000 record per retained ID, in the same relative order | 71,904 |

Match `id` to `CASE_ID` or filter the JSON lines to `benchmark=true` before pairing them with SDF records. An excluded ID has a `reason` and no SDF record. A retained ID has a complete graph whether or not its metadata contains an `assignment`.

### Look up ABATUT

The example uses RDKit. Run `uv sync --locked` to install the project dependencies, then run the Python code in the project environment. Disable sanitization to inspect the written integer bond orders and keep all explicit hydrogen atoms.

```python
import json
from pathlib import Path

from rdkit import Chem

case = "ABATUT"
parts = json.loads(Path("manifest.json").read_text())["parts"]
part = next(p for p in parts if p["first"] <= case <= p["last"])
with open(part["metadata"]) as records:
    row = next(r for r in map(json.loads, records) if r["id"] == case)

if row["status"] == "excluded":
    print(case, row["reason"])
else:
    with open(part["sdf"], "rb") as stream:
        reader = Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False)
        mol = next(m for m in reader if m.GetProp("CASE_ID") == case)
    print(case, row["status"], mol.GetProp("GRAPH_SOURCE"))
    metal = row["constraints"]["metal"]
    for donor, order in row["constraints"]["metal_multiples"]:
        bond = mol.GetBondBetweenAtoms(donor - 1, metal - 1)
        print(donor, metal, order, bond.GetBondType())
```

Expected output for ABATUT

```text
ABATUT retained CSD smiles_csd_api
2 1 3 DATIVE
```

The assigned order of Co1≡N2 is 3. N2 also has a single bond to C12. The SDF represents the metal contact as N2²⁻→Co1³⁺. The JSON pair `[2,3]` records the donor index and assigned order. The metal index is stored separately. All XYZ indices start at 1. Subtract one for RDKit.

### SDF properties

| Property | How to use it |
| --- | --- |
| `CASE_ID`, `INPUT_CHARGE`, `INPUT_MULTIPLICITY` | Join records and recover the net charge and singlet calculation convention. |
| `GRAPH_SOURCE` | Identify a mapped CSD structure or a graph inferred entirely from XYZ, charge and WBOs. |
| `INFERRED_ASSIGNMENT` | Parse this JSON object for the [20,148 inferred records](#inspect-an-inference). Direct records omit the property. |
| `PAIRED_CARBENES` | Read the JSON array of one-based carbon indices before removing the metal. Only structures with a covalent M=C bond carry this field. |
| `XYZ_SHA256`, `GRAPH_SHA256`, `WBO_SHA256` | Check the original XYZ, the mol block and the selected run's WBO file. |
| `UPSTREAM_SMILES` | Read the original tmQMg label for a separate comparison. An empty value indicates a missing label. |

**When removing a metal**, preserve one lone pair and zero unpaired electrons on each listed M=C carbon. In CEZPAC, `PAIRED_CARBENES` is `[16,40]`, so the RDKit indices are 15 and 39 before atom removal. Save the indices before renumbering and remap them if needed. Reading only the mol block discards this instruction. The manifest hashes the complete SDF, including its properties.

### JSONL fields

To recover the original XYZ bytes, replace the comment line (for example, `id=ABATUT charge=0 multiplicity=1`) with a blank line. Leave the other bytes unchanged.

| Field | Meaning |
| --- | --- |
| `id`, `charge`, `multiplicity`, `xyz_sha256` | Input ID, total charge, calculation multiplicity and digest of the original XYZ with a blank comment line. |
| `status`, `benchmark` | The only statuses are `retained` and `excluded`. Only retained records have `benchmark=true`. |
| `csd_input` | Same-ID row number with the header counted as line 1, field name, SHA-256 of the UTF-8 raw string and heaviest-fragment formula. Null indicates no matching row. A row may supply a formula even when the API structure field contains a missing-value placeholder. |
| `primary_spin` | Optional published observations, source hashes and hydrogen-count histograms. |
| `gxtb` | All archived runs for the ID, with cohort, command options, state, energy, orbital gap, full-precision WBO triples and WBO file digest. An empty list denotes no archived run. |
| `original_smiles` | Original tmQMg label for downstream analysis. An empty string denotes no label. |
| `reason`, `detail` | Exclusion reason and diagnostic data. For `missing_input_hydrogen`, `xyz_h` gives the H count and `missing_h` the deficit relative to `formula_heaviest_fragment`. |
| `graph_source`, `graph_sha256` | Retained structures identify `CSD smiles_csd_api` or `XYZ + g-xTB WBO` and the SHA-256 of the mol block through the newline after `M  END`. |
| `constraints.source_to_xyz` | XYZ indices for raw SMILES atoms in parser order, before H expansion. Empty when no usable API structure is available. |
| `constraints.metal`, `constraints.donors` | Metal index and sorted donor indices for directed coordination bonds. |
| `constraints.metal_multiples` | Sorted `[donor,order]` pairs for metal double and triple bonds encoded as type 9. The order is the assigned integer before conversion, including inferred orders when applicable. An empty list means no such conversion. Covalent M=C and M=B double bonds appear directly in the SDF and contribute two units to each atom’s valence. |
| `constraints.paired_carbenes` | Sorted, one-based XYZ indices of all neutral M=C carbons. The SDF field `PAIRED_CARBENES` stores the same JSON array. Both fields are present exactly when the graph contains M=C. |
| `constraints.charges`, `constraints.valences` | Formal charges and covalent bond-order sums in XYZ order. Directed bonds are excluded from these sums. |
| `constraints.unresolved` | Aromatic pairs in the final fit. The name refers to the input to that fit. The SDF carries their resolved integer orders. |
| `wbo_analysis.cohort`, `wbo_optimization` | Chosen run, number of fitted aromatic edges and squared error for those edges. |
| `assignment` | Per-ID inference details for 20,148 retained records. Direct assignments omit this key. |

## Inspect an inference

The [CSV index](tables/inferred-assignments.csv) lets you inspect an inference without reading the SDF. Its `assignment` column contains the same JSON object as the JSONL `assignment` field and the SDF `INFERRED_ASSIGNMENT` property. To inspect BIFWUI with the Python standard library, run

```python
import csv
import json

with open("evidence/tables/inferred-assignments.csv", newline="") as stream:
    record = next(r for r in csv.DictReader(stream) if r["id"] == "BIFWUI")
assignment = json.loads(record["assignment"])
print(assignment["edits"])
```

The result is `[[1, 4, 1, 0], [4, 10, 0, 1]]`. The first entry removes Zn1–Cl4. The second adds Cl4–C10. The respective distances are 4.210 and 1.911 Å. The selected calculation reports a WBO of 0.795 for Cl4–C10 and no value for Zn1–Cl4. An unreported WBO is a missing observation.

| Key in `assignment` | Interpretation |
| --- | --- |
| `reason`, `detail` | First condition that triggered inference, with the input diagnostics. A missing measurement at this step can be supplied by a supplemental run. |
| `detail.ligand_states` | Optional list of [local ligand assignments](methods.md#local-ligand-assignments). Each item records the rule in `kind` and the XYZ indices in `atoms`. An inferred `metal_carbon_double` lists M and C. A nitrosyl lists M, N, O in that order, with `angle_deg`, `no_angstrom` and `no_wbo`. |
| `mapping` | `standard` or `relaxed` for a mapped CSD structure, `none` for a graph derived from XYZ and WBOs. |
| `edits` | Each `[i,j,source,selected]` gives a changed bond between mapped atoms. Zero means absent, 1.5 denotes source aromatic notation, 9 denotes a directed contact. With no source, every edge is listed. |
| `aromatic`, `donors` | Fitted aromatic pairs and indices of atoms donating to the metal. Routine resolution of aromatic orders and conversion of assigned metal bonds to type 9 are omitted from `edits`. A changed source order or contact remains an edit. |
| `hydrogens`, `bracket_h` | Every `[H,parent]` and each `[atom,written_H,assigned_H]` discrepancy for a specified bracket count. The parent is the single-bonded neighbor, including the metal for terminal H. Shared H also appears in `donors`. |
| `charges` | Each `[atom,source,selected]` gives a changed formal charge. Unspecified and unavailable source charges start at zero. |
| `formula_conflict`, `stretched` | Disagreement with the heaviest-fragment formula or charge, and `[i,j,distance_in_Å]` for overlong source contacts without a WBO. |
| `expanded`, `fragments` | Whether the solver needed its second connectivity search and how many connected components the SDF contains. |
| `unmeasured`, `fit` | Selected pairs without a reported WBO, count of observed selected pairs and sum of squared residuals on those pairs. Directed contacts count as one for this diagnostic. |

## Verify and reconstruct

### Verify the files in this checkout

Run the validator with Python 3.10 or later. It uses only the standard library and requires no external downloads.

```bash
python3 scripts/validate.py
```

The validator checks the 164 files under `sha256` in the manifest. They include 150 data and input files, two assignment and exclusion tables, ten log archives, the original log index and the supplemental archive. It also checks ID order, exclusion rules, archived WBO bytes, SDF coordinates, charges, donor directions, pairing indices and the optimum of the aromatic fit. The first line reports the input counts.

```text
Verified 74,547 inputs, 71,904 retained (51,756 direct and 20,148 inferred) and 2,643 excluded.
```

The project pins Python 3.10 for the [locked environment](../uv.lock) and supports Python 3.10 through 3.12. Use [uv](https://docs.astral.sh/uv/) to run the test suite. The default installation skips the three tests that need the optional comparator.

```bash
uv sync --locked
uv run --locked python -m unittest discover -s tests
```

### Check the original sources

Place the inputs for the checks you need under `raw/`. Keep the filenames and contents unchanged because the scripts verify their digests.

| Task | Files in `raw/` | Source |
| --- | --- | --- |
| Audit the CSD mapping and original bond orders | `csd_smiles.csv` | [Jensen Group CSD transcription](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs) |
| Check upstream coordinates, charges and labels | `tmQMg_properties_and_targets.csv` and `tmQMg_xyz.zip` | [tmQMg revision used here](https://github.com/uiocompcat/tmQMg/tree/e1dc9887b8f20a217a1db6ca972d726bcbaab45b/data) |
| Rebuild spin observations | `Supplementary_dataset.tar.gz`, `Ground_state_spin_dataset.tar.gz`, `property_1838.txt`, `property_2063.txt` and `data.tar.gz` | [TM-GSspin](https://doi.org/10.24435/materialscloud:jx-a5) for the first four files and [TM-GSspinPlus](https://doi.org/10.24435/materialscloud:pv-nj) for the last |

The first command needs only the CSD CSV beyond the checkout. The second also checks the two tmQMg files.

```bash
uv run --locked python scripts/check_source.py --csd-csv raw/csd_smiles.csv
python3 scripts/validate.py --upstream-csv raw/tmQMg_properties_and_targets.csv \
  --upstream-xyz raw/tmQMg_xyz.zip --csd-csv raw/csd_smiles.csv
```

For the 51,756 directly assigned structures, the source audit accounts for 1,781,145 raw CSD edges. Of these, 738,927 keep their specified covalent orders and 765,266 aromatic edges receive integer orders. The other 271,735 single, 4,675 double and 542 triple metal bonds become directed contacts. For inferred records, the audit reconstructs the edit lists, atom charges and hydrogen assignments from the raw API string and the selected graph. It checks another 1,611 assigned double and 51 assigned triple metal bonds encoded as directed contacts. All final graphs include the explicit XYZ hydrogens. [Selection rules and limitations](methods.md)

### Rebuild the reference graphs

Use every input in the table above. The output directory `rebuilt/` must be empty or absent. The spin step reads the tmQMg files as well as the spin archives. Expect 1,499 IDs and 2,252 observations.

```bash
python3 scripts/spin_inputs.py raw raw/spin.json
uv run --locked python scripts/rebuild.py --output rebuilt --jobs 8 \
  --upstream-csv raw/tmQMg_properties_and_targets.csv \
  --upstream-xyz raw/tmQMg_xyz.zip --csd-csv raw/csd_smiles.csv \
  --spin raw/spin.json
python3 scripts/validate.py --root rebuilt
cmp manifest.json rebuilt/manifest.json
```

A successful `cmp` prints nothing. Matching manifests include matching SHA-256 digests for all 164 files under validation. The builder reads the part inventory and input digests from the manifest, the IDs and original `gxtb` observations from the JSONL files, and 146 supplemental runs from [supplemental.zip](gxtb/supplemental.zip). It checks the original runs against the [local log index](gxtb/index.csv) and copies the verified archives into the output. It rebuilds assignments without reading the reference SDF, stored constraints, eligibility decisions or analysis tables. The original tmQMg SMILES enters each output record after assignment.

## g-xTB logs

The [calculation files](gxtb/) cover 72,774 converged runs on 72,727 IDs. An ID can have multiple calculations. Use the pair `(id, cohort)` to select one, or `wbo_analysis.cohort` to find the calculation used for a retained graph.

| Source in the repository | Runs | How to look up a log |
| --- | ---: | --- |
| Ten `logs-XX-YY.tar.xz` archives | 72,628 | Match `id` and `cohort` in [index.csv](gxtb/index.csv). The numbers in the archive name cover five consecutive manifest parts. Read the member named in `log_path`. |
| [supplemental.zip](gxtb/supplemental.zip) | 146 | Read the ZIP's `index.csv`. This archive also contains `runs.json` and the raw WBO files. |

The ten archives cover 72,581 IDs, with 61,737 main runs, 2,200 controls and 8,691 additional controls. For example, ABATUT is in part 1. Its main log is `logs/main/ABATUT.log` in `logs-01-05.tar.xz`. To read it without extracting the full archive, run

```bash
tar -xOf evidence/gxtb/logs-01-05.tar.xz logs/main/ABATUT.log | tail
```

Eight supplemental runs contribute to inferred structures. The remaining 138 cover excluded inputs. Full-precision WBO pairs for all cohorts are in the JSONL files. The [combined download](#packaging) has one index for both sources. The `source_shard` column records the original calculation location. Use `log_path` to read the archived bytes.

### Repeat a calculation

Keep the `bin/xtb` and `share/xtb` directories together when unpacking [g-xTB v2.0.0](https://github.com/grimme-lab/g-xtb/releases/tag/v2.0.0). The script checks the executable digest, sets `XTBPATH` from the installation directory, restores the original XYZ and reuses the recorded options.

```bash
python3 scripts/rerun_gxtb.py --xtb /path/to/bin/xtb ABATUT > rerun.csv
```

The CSV reports whether the WBO bytes match, the maximum absolute WBO difference, and differences in energy and orbital gap. This command leaves the archived observations intact. Omitting the ID requests every archived calculation.

## Analysis and equivalence

The first three commands regenerate the [metal contact counts](tables/metal-bond-types.csv), [upstream checks](results.md#direct-checks) and figures. They write under `rebuilt/evidence/` so that you can compare them with the checked-in files. Omit `--root rebuilt` to regenerate them in the checkout.

```bash
python3 scripts/metal_contacts.py --root rebuilt
uv run --locked python scripts/upstream_issues.py --root rebuilt --jobs 8
uv run --locked python scripts/figures.py --root rebuilt
```

### Optional comparison with upstream SMILES

The [comparison script](../scripts/rescore.py) reads the upstream SMILES and the finished reference graph from each retained SDF record. Its CSV contains one verdict per ID. It compares two supplied graphs and generates no candidates from XYZ.

```bash
uv run --locked --extra scoring python -m unittest discover -s tests
uv run --locked --extra scoring python scripts/rescore.py --jobs 8 > equivalence.csv
cmp equivalence.csv evidence/tables/equivalence-rescore.csv
```

The MolGR 0.1.12 C++ comparator ignores chirality and metal coordination bonds. The script sets `max_resonance=100000` and a 60-second timeout per pair. A timeout produces an inconclusive verdict. If `cmp` reports a difference, inspect the ID and reason columns in both files. See the [verdict counts](results.md#optional-graph-equivalence-check).

For an external comparison, pass the unsanitized SDF molecule with explicit H atoms to `equivalence_reference(mol)` in [rescore.py](../scripts/rescore.py). The function checks the pairing list against the bonds and sets the comparator’s electron properties on a copy. It leaves the original molecule and the other graph unchanged. Use `ref.ToBinary(Chem.PropertyPickleOptions.AtomProps)` to carry those properties across processes. The default RDKit pickle drops them.

## Packaging

The following commands run independently with the Python standard library. Neither requires a network connection or a prebuilt archive in `dist/`.

```bash
python3 scripts/package.py
python3 scripts/package_gxtb_logs.py
```

- `dist/tmqmg-corrected.tar.gz` contains the 50 SDF files, `SHA256SUMS`, `VERSION` and [source notices](../sources/DATA-LICENSE.md).
- `dist/tmqmg-corrected-gxtb-logs/` contains the complete ZIP of 72,774 logs, a standalone CSV index and `SHA256SUMS`. The packager verifies each archived log against its index and the recorded calculation, then reads the output ZIP back. If the directory exists, choose a fresh parent with `--output-dir`.

### Release from a tag

Use `python3 scripts/package.py --bundle` in a clean checkout at the tag `v<version>` matching the [manifest](../manifest.json). This command builds all assets directly in a temporary directory and verifies the contents before placing them under `dist/tmqmg-corrected-<version>/`. The bundle contains a repository snapshot, SDF archive, combined log ZIP, log index, README and checksums. Run `sha256sum -c SHA256SUMS` inside the bundle to verify the downloads.

The [release workflow](../.github/workflows/release.yml) runs on a matching tag push or manual dispatch for an existing tag. It checks the tagged files, builds the bundle, uploads the files to a draft and compares all remote SHA-256 digests with the local digests before publication. A rerun can complete a draft. Published releases are left intact.
