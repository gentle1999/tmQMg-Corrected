# tmQMg-Corrected

**71,904 transition-metal complexes, each with one reference Lewis structure.** Every structure keeps the atom order, coordinates and net charge of its tmQMg input. The V3000 SDF files include explicit hydrogens, integer covalent bond orders and directed donor-to-metal bonds.

[SDF files](data/) · [Read a record](evidence/data.md#reading-a-record) · [Assignment rules](evidence/methods.md) · [Analysis and examples](evidence/results.md) · [Attribution](sources/DATA-LICENSE.md)

## Find a record

The [manifest](manifest.json) lists the ID ranges and checksums for 50 parts. The [XYZ and JSONL files](evidence/inputs/) cover all 74,547 inputs. The SDF files contain only retained IDs. Match the JSONL `id` to the SDF `CASE_ID`. Skipping this step can shift every record after an exclusion.

| Outcome | IDs | Where to look |
| --- | ---: | --- |
| Direct | 51,756 | The [SDF](data/) gives the structure. The JSONL record gives the atom mapping, formal charges and aromatic bond assignments. |
| Inferred | 20,148 | The SDF gives the structure. The [assignment index](evidence/tables/inferred-assignments.csv) explains what required inference and lists the affected sites. |
| Excluded | 2,643 | The [exclusion index](evidence/tables/excluded-records.csv) gives the reason. These inputs have no reference graph. |

[Read ABATUT with RDKit](evidence/data.md#reading-a-record) to see how a specified Co≡N bond becomes a directed contact. [Inspect BIFWUI](evidence/data.md#inspect-an-inference) to trace a change in connectivity. All stored atom indices start at 1. RDKit indices start at 0.

![51,756 direct assignments, 20,148 inferred assignments and 2,643 exclusions.](evidence/figures/input-overview.png)

## How the structures are selected

The builder starts from the same-ID Cambridge Structural Database (CSD) API record when available. It keeps specified bonds where compatible with the input atoms, valence and charge. It uses g-xTB Wiberg bond orders (WBOs) to resolve aromatic positions and evaluate local conflicts. The [methods](evidence/methods.md) describe the rules for selecting one Lewis form when several fit the observations.

Of the 65,639 structures mapped to CSD, 51,756 are direct and 13,883 involve an inference. For the other 6,265 structures, the builder uses XYZ coordinates, net charge and WBOs to infer the entire graph. The [input checks](evidence/methods.md#input-checks) exclude 886 hydrogen-deficient inputs, 1,161 boron cages, 315 boron hydride bridge cases and 281 spin mismatches.

## Analysis of upstream tmQMg labels

Of the 71,904 retained complexes, 71,667 have an upstream SMILES and 237 lack one. The [five direct checks](evidence/results.md#direct-checks) flag [4,842 distinct IDs](evidence/tables/upstream-issue-types.csv). **202 labels conflict with the input charge or electron count**, including all 193 with a composition mismatch. Other flags can reflect the choice of Lewis representation.

![Counts for the five direct checks of upstream tmQMg labels.](evidence/figures/upstream-issue-distribution.png)

## Upstream errors and structural differences

Each pair shows the upstream tmQMg label on the **left** and the reference structure on the **right**, using the same XYZ coordinates. [Detailed comparisons](evidence/results.md#six-structure-comparisons) · [Bond lengths and WBOs](evidence/tables/example-bonds.csv)

### DEFWIY · Two missing C≡C bonds

The upstream label gives both alkynyl C–C bonds order one and assigns −3 to each Au-bound carbon. Both bonds measure **1.250 Å** and have a g-xTB WBO of **2.641**. The same-ID CSD record specifies two triple bonds. The reference gives each alkynyl donor charge −1 and Au1 charge +1, preserving the total charge of −1.

![DEFWIY. Two C–C single bonds on the left become C≡C triple bonds on the right.](evidence/figures/defwiy-3d.svg)

### JEGLOA · A detached methyl group

The upstream label splits dimethyl selenide into CH₃Se⁻ and a separate CH₃⁻. The reference connects both methyl groups to Se and shows both chlorides as Cl⁻→Ru²⁺. The two Se–C distances are **1.954 and 1.960 Å**, with WBOs of **0.979 and 0.986**.

![JEGLOA. One methyl group is detached on the left. Both are bonded to selenium on the right.](evidence/figures/jegloa-3d.svg)

### RAWVAN · Three disconnected oxygen atoms

The upstream label gives Cl only one O neighbor and leaves three isolated O²⁻ ions. The CSD record connects all four oxygens to Cl. The selected Lewis structure keeps those four connections, with Cl–O distances of **1.501–1.536 Å**. O3⁻ donates to Ag⁺. The missing Cl–O connections explain the connectivity flag.

![RAWVAN. Three isolated oxygen ions on the left are connected to Cl on the right. The inset shows all four oxygen sites.](evidence/figures/rawvan-3d.svg)

### ERULUB · Two electrons missing from the upstream count

The input is neutral and has **302 electrons**. The upstream label has charge **+2** and gives **300 electrons**. In the reference, three methyl carbons and S2 each carry −1 and donate to Pt⁴⁺. Both S=O bonds remain double. The charges sum to zero.

![ERULUB. The upstream charge is +2 and the reference charge is zero. Both graphs show two S=O bonds.](evidence/figures/erulub-3d.svg)

### ABEVAG · Fifteen extra hydrogens

The upstream SMILES expands to **30 H atoms**. The XYZ and CSD formula each contain **15**. Writing each of five acetonitrile ligands as CH₃–CH₂–NH adds three H atoms per ligand. The reference restores five C≡N bonds.

![ABEVAG. The five upstream ligands imply 30 hydrogen atoms. Five CH₃–C≡N ligands account for the 15 present in XYZ.](evidence/figures/abevag-3d.svg)

### CUDBOU · Alternating charges on four adjacent ring carbons

The upstream graph assigns **−1, +1, −1, +1** to C10, C12, C14 and C16. All four carbons are neutral in the selected aromatic assignment, which places the double bonds at C10=C12 and C14=C16.

![CUDBOU. The inset compares four charged carbons with the neutral C10=C12–C14=C16 segment at the same sites.](evidence/figures/cudbou-3d.svg)

## Verification and reuse

From the repository root, run the standard-library validator with Python 3.10 or later.

```bash
python3 scripts/validate.py
```

The first line should report 74,547 inputs, 71,904 retained and 2,643 excluded. The [reproduction guide](evidence/data.md#verify-and-reconstruct) covers source verification, rebuilding and analysis. The repository includes [all 72,774 g-xTB logs](evidence/data.md#g-xtb-logs). You can [build the SDF and log archives](evidence/data.md#packaging) from the checkout with Python alone.

The optional [graph equivalence check](evidence/results.md#optional-graph-equivalence-check) compares upstream SMILES with the finished SDF. Structure assignment, the five direct checks and example selection run independently of this comparison.

The new Lewis annotations use CC BY 4.0. See the [source notices and citation](sources/DATA-LICENSE.md) for attribution and the terms of the underlying data.
