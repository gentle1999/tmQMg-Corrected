# Reference structures and upstream tmQMg labels

[Dataset overview](../README.md) · [Assignment rules](methods.md) · [Reproduction guide](data.md#analysis-and-equivalence)

## What the comparison measures

All 71,904 retained complexes have a reference graph. The [coverage table](tables/upstream-coverage.csv) lists 71,667 upstream SMILES that can be read with sanitization disabled and 237 inputs with no upstream label. The analysis includes direct and inferred assignments and excludes inputs without a reference graph.

The [five direct checks](#direct-checks) flag 4,842 distinct IDs. **202 upstream labels disagree with the charge or electron count implied by the input.** All 193 composition mismatches fall in this group. The other nine cases have the correct elemental composition. Differences in ligand connectivity, integer bond order and charge placement require interpretation in the context of each structure.

[Six comparisons in 3D](#six-structure-comparisons) · [Additional 2D examples](#additional-2d-examples) · [Metal bonds and formal charge](#metal-bonds-and-formal-charge) · [Carbonyl geometry](#carbonyls-and-optimized-geometry) · [Graph equivalence](#optional-graph-equivalence-check)

## Direct checks

The [per-ID table](tables/upstream-issue-types.csv) has one row per flagged ID. The counts overlap. Of the 4,842 IDs, 4,495 meet one criterion, 162 meet two, 178 meet three and seven meet four.

| Check | IDs | What the code tests |
| --- | ---: | --- |
| Intraligand bond order | 4,233 | For the same ligand skeleton, written bond orders differ and the collection of (net charge, total H count) pairs across ligand copies also differs. |
| Connectivity | 622 | The metal-free heavy-atom skeletons differ, or H atoms occupy different sites at matching total composition. |
| Alternating charges | 131 | An upstream three-site path with alternating charge signs becomes neutral and conjugated or aromatic. Each side must have a single distinct form for that ligand skeleton, and the forms must differ in net charge or H count. |
| Electronic state | 202 | The label disagrees with the input charge or electron count, or its electron count conflicts with the input multiplicity. |
| Composition | 193 | Element counts, including hydrogen, differ from XYZ. |

Of the 202 electronic-state flags, 47 involve only a net charge discrepancy, 142 only an electron count discrepancy and 13 both. In 55 of these cases the electron count also conflicts with singlet parity. Of the 622 connectivity flags, 530 involve only the heavy-atom skeleton, 88 only H placement and four both.

![Number of comparable pairs meeting each direct check.](figures/upstream-issue-distribution.png)

The [ligand records](tables/ligand-edits.jsonl) group metal-free fragments by heavy-atom skeleton. For matched groups the analysis compares distributions at symmetry-related sites. Unmatched groups retain the affected neighbors. The [classification code](../scripts/upstream_issues.py) and [fragment analysis](../scripts/ligand_edits.py) describe each field.

## Six structure comparisons

The [example index](tables/examples.csv) identifies the primary check illustrated by each pair. ERULUB shows a charge error at fixed composition. ABEVAG shows how an incorrect bond order changes the hydrogen inventory.

Each pair shows the upstream label on the left and the reference SDF on the right. Both use the input XYZ positions. The [rendering script](../scripts/case_studies.py) aligns heavy atoms for illustration after structure selection. The [bond table](tables/example-bonds.csv) gives one-based XYZ indices, distances in Å and the Wiberg bond orders (WBOs) from the selected g-xTB run. In the two order columns, 0 denotes an absent bond and 9 a directed donor-to-metal contact. An empty WBO cell denotes an unreported value.

### DEFWIY · Two missing C≡C bonds

The two highlighted pairs are C13–C14 and C38–C39. Each measures 1.249722 Å. The upstream graph writes C13 and C38 as −3 donors to Au1 with formal charge +5. The reference gives each alkynyl carbon charge −1. Both donate to Au1, which carries +1. The total charge is −1 in both graphs. The CSD triple bonds and the two WBOs near 2.641 identify the local bond-order discrepancy independently of the metal charge. [Same-ID CSD API record](https://github.com/jensengroup/xyz2mol_tm/blob/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs/csd_smiles.csv#L48402)

![DEFWIY. Two C–C single bonds on the left become C≡C triple bonds on the right.](figures/defwiy-3d.svg)

### JEGLOA · A detached methyl group

The upstream SMILES has two connected components. The same-ID API record connects both methyl groups to Se2, yielding a single complex with a neutral dimethyl selenide ligand. Cl3⁻ and Cl4⁻ both donate to Ru1²⁺. Se2 and the three [C⁻]≡[O⁺] carbonyls also coordinate through type 9 bonds. The two methyl groups are interchangeable in the skeleton. The figure places the detached methyl at C11 for illustration. The table reports both Se2–C11 and Se2–C15 because the upstream label alone cannot identify the detached site uniquely. [Same-ID CSD API record](https://github.com/jensengroup/xyz2mol_tm/blob/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs/csd_smiles.csv#L174389)

![JEGLOA. One methyl group is detached on the left. Both are bonded to selenium on the right.](figures/jegloa-3d.svg)

### RAWVAN · Three disconnected oxygen atoms

The upstream graph has five components. One contains a single Cl–O bond and three consist of isolated O²⁻ ions. The CSD API record connects Ag1–O3 and all four Cl–O pairs. The [inferred assignment](tables/inferred-assignments.csv) keeps these contacts and changes three written Cl=O bonds to single bonds. The four Cl–O WBOs span 1.457–1.605. The calculation reports no WBO for Ag1–O3 at 2.916 Å.

For display, O3 represents the oxygen in the upstream Cl–O fragment. The other three oxygen sites are interchangeable in that label. O3⁻ donates to Ag1⁺. The upstream label assigns +7 to Ag1. The missing Cl–O connections trigger the flag. [Same-ID CSD API record](https://github.com/jensengroup/xyz2mol_tm/blob/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs/csd_smiles.csv#L190037)

![RAWVAN. Three isolated oxygen ions on the left are connected to Cl on the right. The inset shows all four oxygen sites.](figures/rawvan-3d.svg)

### ERULUB · Two electrons missing from the upstream count

The upstream label assigns +4 to Pt1, +1 to S2 and −1 to each of C24, C28 and C32. These charges sum to +2. The reference retains Pt1⁴⁺ and the three methyl anions. It assigns −1 to S2 and zero to the two N donors, giving zero total charge. All six contacts point to Pt1. Both representations contain S2=O3 and S2=O4. Their distances are 1.513 and 1.507 Å, with WBOs of 1.651 and 1.678. The electron count follows from the sum of atomic numbers minus the net charge. [Same-ID CSD API record](https://github.com/jensengroup/xyz2mol_tm/blob/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs/csd_smiles.csv#L141694)

![ERULUB. The upstream charge is +2 and the reference charge is zero. Both graphs show two S=O bonds.](figures/erulub-3d.svg)

### ABEVAG · Fifteen extra hydrogens

The upstream C–N single bonds imply two additional H atoms at each methylene and one at each N. The five C–N distances span 1.169–1.171 Å, with WBOs of 2.762–2.777. The API record specifies five C≡N bonds. All 15 XYZ hydrogens are on methyl groups. Five neutral nitrile N atoms and three Br⁻ ions donate to La³⁺. The figure shows surplus implicit H in the upstream atom labels without inventing coordinates.

Both graphs are neutral. The upstream composition gives 287 electrons and the XYZ gives 272. ABEVAG contributes to the bond-order, composition and electronic-state checks. It passes the missing-H screen because the XYZ agrees with the CSD formula. [Same-ID CSD API record](https://github.com/jensengroup/xyz2mol_tm/blob/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs/csd_smiles.csv#L227690)

![ABEVAG. The five upstream ligands imply 30 hydrogen atoms. Five CH₃–C≡N ligands account for the 15 present in XYZ.](figures/abevag-3d.svg)

### CUDBOU · Alternating charges on four adjacent ring carbons

The highlighted sequence runs from C10 through C12 and C14 to C16. C8 also carries −1 upstream, so the alternating pattern covers only part of the six-membered ring. The CSD record marks the ring as aromatic. The fit chooses integer orders across the whole ring under the valence constraints. In the reference, Cl2⁻ and the aryl carbon C7⁻ donate to Pd1²⁺ along with two neutral N donors. Both complexes have zero net charge. This case contributes to both the intraligand bond-order and alternating-charge checks. [Same-ID CSD API record](https://github.com/jensengroup/xyz2mol_tm/blob/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs/csd_smiles.csv#L125001)

![CUDBOU. The inset compares four charged carbons with the neutral C10=C12–C14=C16 segment at the same sites.](figures/cudbou-3d.svg)

## Additional 2D examples

The [selection script](../scripts/examples.py) also draws one compact example for each direct check. These diagrams use 2D layouts.

### SEVROA · Intraligand bond order

The upstream label gives Se2–N8 a single bond. The same-ID CSD API record specifies W=N=Se. The reference retains Se2=N8 even though its g-xTB WBO is 1.080. It represents the metal contact as N8⁻→W1 and records `[8,2]` in `constraints.metal_multiples`.

![SEVROA upstream and selected structures.](figures/example-bond_order.svg)

### XIWZIM · Connectivity

Removing the metal gives four fragments in both representations. The upstream heavy-atom graph has seven bonds and the selected graph has eight.

![XIWZIM connectivity in the two representations.](figures/example-connectivity.svg)

### RUQROM · Charge and electron count

The upstream label carries charge +1 and contains 241 electrons. The neutral input has 242 electrons.

![RUQROM charge and electron counts.](figures/example-electronic_state.svg)

### BUWQIW · Composition

The upstream tmQMg label contains 17 H atoms. The XYZ and the same-ID CSD formula both contain 15. The heavy-atom inventories agree. BUWQIW therefore passes the [hydrogen inventory screen](methods.md#input-checks) and appears here because the upstream label differs from the XYZ.

![BUWQIW hydrogen inventories.](figures/example-composition.svg)

### FURROZ · Alternating charges

The upstream representation has 11 formally charged atoms. The selected structure has six. The check evaluates the conjugated sites shown here.

![FURROZ distribution of formal charges.](figures/example-alternating_charges.svg)

## Metal bonds and formal charge

The [metal bond table](tables/metal-bond-types.csv) groups 406,821 contacts across 71,904 structures by metal and ligand element. Of these, **403,786 are directed donor-to-metal bonds**, 2,363 are covalent single bonds and 672 are covalent double bonds. The double bonds comprise 668 M=C and four M=B bonds. The single bonds include 1,742 terminal H atoms and 621 contacts to B, P, Si, As or I.

Across 5,299 complexes, `constraints.metal_multiples` records 6,286 double and 593 triple orders assigned before the conversion to type 9. The [source audit](../scripts/check_source.py) checks the donor position, charge and direction. A terminal oxo group gives O²⁻→M in all 4,143 M=O assignments with no other bond to O. The 17 other M=O assignments each have a ligand single bond at O and give O⁻→M.

- **Halides and hydrogen.** All 47,026 terminal halogen sites carry −1 and donate to the metal. All 5,188 Ru–Cl contacts are directed, including 5,183 chlorides and five neutral Cl sites that retain a C–Cl bond in AWICIU, KEPNUR and KEPREC. The 1,742 terminal H atoms in 1,379 complexes are neutral and form ordinary single bonds to the metal. Another 109 H atoms have a ligand single bond and a directed H→M contact.
- **Carbon.** Of 161,832 metal–carbon contacts, 161,164 are directed and 668 are [covalent double bonds](#metalcarbon-double-bonds). The directed contacts include 939 assigned double bonds represented as D⁺=C⁻→M. A further 148 donors carry −3. HETFER and NACPAI illustrate [inferred C,O coordination](methods.md#valence-and-charge) where the selected form includes directed contacts at both ends of C=O.
- **π coordination.** In ABAZEK, C49, C52 and C54 all donate to Pd1, including C52 with WBO 0.144. In ADIXOA, all five carbons C8–C12 donate to Zr1. The ring contains two double bonds and C9 carries −1. The [inferred assignments](tables/inferred-assignments.csv) give the individual contacts. All 12,297 contacts identified by the [continuous carbon group rule](methods.md#candidate-connections) in the absence of a CSD structure are directed. The count is by atom, so each η⁵ ring contributes five contacts.

The [metal audit](tables/metal-valence-audit.csv) reports 5,159 differences in formal charge among 71,667 pairs. This count depends on how metal contacts are represented. The five direct checks do not flag a metal on the basis of its formal charge. The complete retained set includes **4,923 structures with zero metal formal charge** and 147 with negative metal formal charge. Neither value by itself identifies a physical oxidation state.

### Metal–carbon double bonds

The 668 M=C bonds occur in 658 complexes. Ten complexes contain two such sites. In 550 cases carbon has two ligand single bonds. In 118 it has one ligand double bond. A double bond to the metal gives each of these carbons a covalent bond-order sum of four and formal charge zero. Each complex retains its input charge.

All 668 carbons have zero unpaired electrons under the singlet convention. [The pairing list](data.md#reading-a-record) covers 302 directly assigned and 356 inferred structures. The validator checks that every M=C carbon appears exactly once, including both sites in each of the ten complexes with two M=C bonds.

The same-ID CSD structures specify 578 of the double bonds. They specify a single bond at 71 other sites, and 19 sites lack an API structure. The [assignment index](tables/inferred-assignments.csv) identifies those 90 inferred double bonds by their metal and carbon indices in `detail.ligand_states`. These covalent bonds do not enter `constraints.metal_multiples`, which tracks conversion to directed bonds.

- In **AGUXIK**, the raw Pd1=C5 double bond and the C5–C6 and C5–C19 single bonds give C5 four units of valence. Pd1 carries +2.
- In **CEZPAC**, C16 and C40 each have two ligand single bonds. The builder assigns Mo1=C16 and Mo1=C40, records both changes from single bonds and gives Mo1 formal charge zero.

### Terminal nitrosyls

The reference graphs contain 1,110 terminal M–N–O sites. The [site checks](methods.md#local-ligand-assignments) assign N≡O⁺ at 1,031 sites in 937 records. Of these records, 831 have a mapped CSD structure and 106 lack a usable API structure. The [assignment index](tables/inferred-assignments.csv) gives the angle, distance and WBO for each inferred site. Four sites already have a specified N≡O triple bond (CEHFOK, KOBNIY, KUPJAG and KURFOS). The other 75 retain an N=O double bond. The angle and WBO thresholds select one Lewis form for this dataset. They cannot establish a physical oxidation state.

In [DPPNFE](https://www.winter.group.shef.ac.uk/chemdex/node/17033), the API string uses two N–O single bonds. The Fe19–N35–O36 and Fe19–N38–O40 angles are 177.713° and 177.720°. Both N–O bonds measure 1.186 Å and have WBO 1.638. The selected form has two N≡O⁺ ligands and formal charge −2 on Fe19, giving a neutral complex. The [crystal structure report](https://doi.org/10.1016/S0022-328X(00)88188-7) identifies the dinitrosyl complex.

HIKPUP illustrates why the test runs separately at each site. The Fe1–N5–O2 and Fe1–N6–O3 angles are 174.297° and 160.231°, respectively. Both pass the angle test. The two N–O distances are 1.184 and 1.180 Å, with WBOs of 1.659 and 1.697. Both sites meet the remaining criteria.

### Terminal borylenes

In four complexes the same-ID CSD record specifies (CO)₅M=B–R. The metal double bond and the substituent single bond give neutral B a covalent sum of three. Forcing a detached octet onto this electron-deficient site would assign four excess negative charges. The reference retains M=B and gives both B and M formal charge zero. The five C⁻≡O⁺ ligands are individually neutral. The literature describes [terminal Cr and W terphenyl borylenes](https://pubmed.ncbi.nlm.nih.gov/29498441/) and the [silyl-substituted chromium borylene](https://pubmed.ncbi.nlm.nih.gov/29712099/).

| ID | XYZ sites | M–B length (Å) | M–B WBO | B–R WBO |
| --- | --- | ---: | ---: | ---: |
| HICJAH | W15=B1–C3 | 2.111 | 1.256 | 1.095 |
| HICKOW | W1=B2–C13 | 2.104 | 1.269 | 1.097 |
| LEGZOP | Cr1=B3–C2 | 1.902 | 1.329 | 1.100 |
| ODAKUZ | Cr1=B23–Si2 | 1.884 | 1.416 | 1.012 |

### Pyridine N-oxides

KAZNII contains methyltrioxorhenium bound to 4-tert-butylpyridine N-oxide. The [reported adduct](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/chem.200600863) provides chemical context. In the tmQMg geometry, O5–N6 measures 1.294 Å (WBO 1.134) and Re1–O5 measures 2.440 Å (WBO 0.207). The API string omits the N-oxide charge pair. An assignment with neutral N6 and anionic C10 leaves only two ring double bonds and gives the ligand a spurious net charge of −2.

The reference writes O5⁻–N6⁺ with O5 donating to Re1. The [aromatic fit](methods.md#aromatic-positions) selects N6=C12, C8=C9 and C10=C11, with all five ring carbons neutral. The three terminal O²⁻ donors contribute −6, the methyl group contributes −1 and the N-oxide ligand contributes zero. Re1 therefore carries +7 in the neutral graph.

The same charge-pair rule restores the aromatic rings in ECAJIB, ECILIO, EWONIN, FAYKAS, FAYKEW, ISUMEO, QUBVAL, QUBVEP, QUBVIT, RABCUU, RAJMAR, SOJBUO, WUXCOI and WUXCUO. All 14 retain the original total charge. Three also have [edits outside the aromatic ring](tables/inferred-assignments.csv). ECAJIB drops the Cd3–O7 contact, QUBVIT changes N14=O6 to a single bond in a separate nitro group, and RABCUU changes three Cl=O bonds from Cl2 to O15, O16 and O17 to single bonds.

## Carbonyls and optimized geometry

The CSD record and the optimized tmQMg coordinates can support different interpretations. GALZAU and VIDCOA illustrate this limitation. Their reference graphs retain separate C⁻≡O⁺ ligands as specified by the same-ID API structure. Both IDs remain in the dataset.

| ID | Reference connectivity | Contacts in the optimized XYZ | C–O observations |
| --- | --- | --- | --- |
| [GALZAU](inputs/tmqmg-corrected-12.jsonl) | Four CO ligands on Zr1 | C16, C18, C22 and C20 form a ring of close contacts. The four distances are 1.511–1.530 Å with WBOs of 0.953–0.984. | 1.235–1.321 Å, WBO 1.216–1.599 |
| [VIDCOA](inputs/tmqmg-corrected-42.jsonl) | Two CO ligands on Hf1 | C4···C6 measures 1.423 Å with WBO 1.325. C6···P11 measures 1.798 Å with WBO 1.015. | 1.349 and 1.374 Å, WBO 1.176 and 1.038 |

For this check, a terminal CO in the mapped API record has C bonded only to the metal and to a terminal O by a C≡O triple bond. The 65,639 mapped records contain 29,212 such sites. Across 33,405 pairs of these sites in the same complex, the SDF contains no direct C–C, C–O or O–O bond between distinct CO ligands. The five C···C distances below 1.8 Å all occur in the two records above.

The median M–C–O angle across the 29,212 sites is 178.2°. The angles in GALZAU range from 69.8° to 133.6°. In VIDCOA they are 59.2° and 62.4°. Adding C–C bonds while keeping the C≡O triples would violate the carbon valences. The coordinates and WBOs suggest a change in local bonding, but they do not establish a reaction path or unique product. For analyses that require the optimized geometry to preserve the original connectivity, inspect these two cases separately.

## Optional graph equivalence check

The [equivalence table](tables/equivalence-rescore.csv) compares the upstream SMILES with the reference SDF for each retained ID. It measures agreement between the two supplied graphs. The [comparison script](../scripts/rescore.py) uses the MolGR 0.1.12 C++ comparator, ignores stereochemistry and metal coordination bonds, preserves the recorded carbene pairs and allows resonance matches.

| Outcome | IDs |
| --- | ---: |
| Equivalent | 66,259 |
| Not equivalent | 5,246 |
| Inconclusive | 159 |
| Missing upstream SMILES | 237 |
| Failed SMILES sanitization | 3 |
| Total | 71,904 |

The three SMILES that fail sanitization are JULMIO, KADJIK and ZIMYED. The direct checks read these strings with sanitization disabled. A pair can also have different formal metal states without triggering any of the five direct checks. The verdicts play no role in graph construction, flagging or example selection. [Reproduction commands](data.md#optional-comparison-with-upstream-smiles)
