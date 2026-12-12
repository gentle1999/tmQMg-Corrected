# From primary inputs to one Lewis structure

[Dataset overview](../README.md) · [Read a record](data.md#reading-a-record) · [Results](results.md)

Each retained ID has one reference Lewis structure. The tmQMg atom inventory, order, coordinates and total charge stay fixed. The same-ID Cambridge Structural Database (CSD) API record takes precedence for specified bonds. The builder uses g-xTB Wiberg bond orders (WBOs) to choose integer orders at unresolved sites and to evaluate conflicts with valence, charge or local geometry.

## Assignment decisions

1. [Screen the input](#input-checks). An excluded ID keeps its XYZ and metadata and has no SDF record.
2. [Map the CSD structure](#mapping-csd-atoms-to-xyz) when one is available. Preserve specified connectivity and bond orders where feasible, then resolve [aromatic positions](#aromatic-positions) and apply the [metal bond conventions](#bond-types-and-formal-charges).
3. [Infer unresolved assignments](#inferred-assignments) when direct assignment fails. With no usable CSD structure, infer the graph from XYZ, net charge and WBOs.
4. [Check local ligand states](#local-ligand-assignments) on both paths. Record any additional inference, balance the net charge and verify the final ligand valences.

[Direct assignments](#direct-assignment) account for 51,756 structures. The other 20,148 have a complete reference graph and an entry in the [inference index](tables/inferred-assignments.csv). The [data guide](data.md#inspect-an-inference) shows how to read an entry. Both groups follow the same singlet convention.

## Independent inputs

[The builder](../scripts/rebuild.py) reads only the ID and original `gxtb` run fields from each project record. It takes additional WBOs from the [supplemental calculations](gxtb/supplemental.zip). It reads coordinates and charge from the pinned [tmQMg files](https://github.com/uiocompcat/tmQMg/tree/e1dc9887b8f20a217a1db6ca972d726bcbaab45b/data). It verifies the XYZ and WBO hashes against the corresponding calculation indexes. The input multiplicity of one is the singlet calculation convention. The CSV and XYZ files provide no per-ID multiplicity. See the [tmQMg methods](https://doi.org/10.1039/D2DD00129B).

The [CSD transcription](https://github.com/jensengroup/xyz2mol_tm/tree/db2734b084045ef895528c7a3d5040d38da23983/SMILES_csvs) supplies the raw `smiles_csd_api` and `formula_heaviest_fragment` for the same ID. The API string provides the starting ligand and metal bond orders. The builder obtains constraints from these inputs independently for each ID. It adds the original tmQMg SMILES to the output after assignment for [upstream label analysis](results.md#direct-checks).

## Input checks

[The screening code](../scripts/input_checks.py) evaluates hydrogen inventory, then boron contacts, then spin observations. An exclusion takes precedence over a request for inference. The [exclusion index](tables/excluded-records.csv) assigns one reason to each of the 2,643 excluded inputs.

| Recorded reason | IDs | Basis for exclusion |
| --- | ---: | --- |
| `missing_input_hydrogen` | 886 | Hydrogen deficit relative to a matching CSD formula and charge |
| `boron_cage` | 1,161 | Two triangular faces sharing a B–B edge |
| `boron_hydrogen_bridge` | 315 | Explicit B–H–B or B–H–metal bridge with supporting XYZ contacts |
| `spin_mismatch` | 281 | Matched spin observations conflict with the singlet convention |

- **Hydrogen inventory.** When the same-ID CSD heaviest-fragment formula agrees with the XYZ heavy-atom inventory and input charge but specifies more H atoms, the builder excludes that ID as `missing_input_hydrogen`. This rule also applies when the API SMILES is unavailable or its implicit H count differs. The record gives the formula, observed H count and deficit. The 886 exclusions are short by 2,785 H atoms in total. A disagreement about H placement alone does not imply a deficit. For 1,925 retained inputs, no same-ID CSD formula is available for this check.
- **Boron cages.** A B–B contact with two or more common B or C neighbors defines the cage screen. All five contacts of the two triangles must be within 2.05 Å.
- **Bridging H.** The raw record must have the same heavy-atom inventory and an explicit B–H–B or B–H–metal bridge. The XYZ must also contain a hydrogen close to the same combination of partner elements. This screening step precedes site-by-site atom mapping. B–H distances must be at most 1.70 Å and metal–H distances at most the RDKit metal covalent radius plus 0.85 Å. An uncorroborated source bridge triggers inference.
- **Spin.** [The archive reader](../scripts/spin_inputs.py) extracts 2,252 observations for 1,499 IDs from [TM-GSspin](https://doi.org/10.24435/materialscloud:jx-a5) and [TM-GSspinPlus](https://doi.org/10.24435/materialscloud:pv-nj). It matches refcode, charge and element counts. Each H is assigned to the nearest heavy atom for a histogram of attached H counts by element. Consistent histograms and a single reported multiplicity incompatible with the input trigger exclusion. A conflicting multiplicity with uncertain matching triggers inference. The histogram cannot establish site-by-site identity or the ground state at this XYZ. IDs without measurements keep the calculation convention.

## Direct assignment

### Mapping CSD atoms to XYZ

The heaviest-fragment formula must match the input element counts and charge. The builder parses the raw SMILES without sanitization and keeps written H atoms. It requires one connected complex with one transition metal and the input net charge.

[Atom mapping](../scripts/atom_mapping.py) works without WBOs. Each XYZ hydrogen is assigned to its nearest heavy atom. The mapping preserves explicit H vertices and bracket H counts. For unbracketed atoms, a count inferred by the SMILES parser can be replaced by the observed XYZ count. The builder does not add or delete XYZ atoms.

For each element pair, candidate heavy-atom contacts lie within 1.45 times the sum of the RDKit covalent radii. The mapper first tries the shortest contacts in the numbers required by the raw graph, then searches the larger candidate graph if needed. Only edges in the CSD pattern enter the reference. Equivalent assignments favor the inferred H distribution, shorter total length, higher specified orders on shorter contacts and then index order. A search requiring more than 4,096 mappings triggers the relaxed mapping step. Each successful mapping is stored in `constraints.source_to_xyz`.

### Bond types and formal charges

The [builder](../scripts/structure.py) starts with the specified orders and an initial assignment at aromatic positions. The [coordination rules](../scripts/coordination.py) then evaluate each ligand after separating its metal contacts. The covalent sum at the donor determines its closed-shell formal charge. A directed contact runs from that atom to the metal (V3000 type 9) and contributes zero to both covalent sums. The builder retains a covalent bond when the detached site lacks a supported donor state.

For each metal double or triple bond represented as a directed contact, `constraints.metal_multiples` stores the ligand atom's XYZ index and the assigned order. The formal charge depends on the **remaining ligand bonds**. For example, terminal N in M≡N becomes N³⁻→M. A nitrogen with a single bond to R becomes R–N²⁻→M. The same donor rule applies whether the order comes from CSD or an inferred assignment.

| Ligand site | Representation |
| --- | --- |
| Terminal halide | X⁻→M. |
| Hydrogen | Terminal H has a neutral H–M single bond. A shared H stays neutral and retains its ligand single bond and H→M contact. |
| Alkyl, aryl, alkenyl or alkynyl C | A detached sum of three gives C⁻→M. |
| CO and isocyanide | The C donor carries −1. Triple-bonded O or four-valent N carries +1. Each ligand is neutral. |
| N, P or As | Sums of three, two and one give charges 0, −1 and −2. Conversion of a multiple bond also allows sum zero with charge −3. P and As with sum five can donate as neutral atoms at a metal single bond. |
| O, S or Se | A sum of two gives a neutral donor and one gives an anionic donor. A terminal atom with sum zero carries −2. The code also distinguishes higher-valence sulfur and selenium, including S⁺–O⁻ pairs. |
| Coordinated π system | Each participating atom donates to the metal. Integer π bonds and any residual ligand charge are assigned within the ligand. |
| Terminal M=B–R | Retain the CSD double bond. Neutral B has covalent sum three and an incomplete octet. |
| Other metal multiple bonds | If carbon still has ligand bond-order sum two after the adjacent-donor check, it forms a neutral covalent M=C site. Other carbon and silicon donors with supported sum `v` carry charge `v − 4`. In the separate M=B=N motif the B=N bond remains double and the B donor with sum two carries −3. |

The builder resolves the π system as a group. It preserves the required double-bond counts at non-donor sites and maximizes the number of paired eligible sites on the ligand. Among equally paired patterns it prefers the larger sum of WBOs on double bonds, using XYZ indices to break ties. For example, an η⁵ cyclopentadienyl ligand has five C→M contacts, two ring double bonds and a single −1 charge. An η⁶ benzene ligand has six C→M contacts and three ring double bonds. These arrows encode the sites of attachment. Counting each arrow as a separate two-electron donation would give an incorrect electron count.

### Singlet carbene sites

For a carbon with two units of ligand valence, the builder first looks for an adjacent neutral N, P, O, S or Se that can support a closed-shell D⁺=C⁻→M form. The adjacent atom must have a single bond to C and no contact to the metal. Its covalent bond-order sum must be three for N or P and two for O, S or Se. This check also applies when CSD specifies M=C. The builder processes carbon sites in XYZ order and chooses the available partner with the highest C–D WBO, then the lowest XYZ index. Each partner can donate only once. Changing a specified ligand single bond triggers inference and a recorded edit. For example, in ADUZUU, O5–C35 becomes O5⁺=C35⁻ and C35 donates to Ir1.

If the carbon retains a ligand bond-order sum of two, the builder writes a covalent M=C double bond and assigns the carbon zero formal charge. This covers a carbon with two ligand single bonds or one ligand double bond. The metal supplies the two remaining bond-order units. Of 668 final M=C sites, 578 retain a CSD double bond, 71 replace a specified single bond and 19 have no usable CSD structure. The [examples](results.md#metalcarbon-double-bonds) show both cases. A carbon with a single unit of remaining valence in M≡C–R uses C³⁻→M.

The reference convention fixes the carbene electrons as paired for every singlet input. In D⁺=C⁻→M, the C⁻ charge and the three units of ligand bond order already specify a closed-shell donor. For neutral M=C, [`PAIRED_CARBENES`](data.md#reading-a-record) identifies the carbons that retain a lone pair when the metal is removed for comparison. This field covers only the final covalent M=C sites. The intact carbon has four units of covalent bond order and zero radical electrons. The pairing convention describes the selected Lewis form. It makes no experimental ground-state assignment.

### Final graph checks

The metal balances the total input charge. RDKit checks ligand valences before sanitization, then checks for altered charges and ligand radicals. Stereo is assigned from the input XYZ. The [metal bond table](tables/metal-bond-types.csv) summarizes the written contacts. The [metal audit](tables/metal-valence-audit.csv) reports formal charges, including zero and negative values. A formal charge alone cannot establish an oxidation state.

### Aromatic positions

For a pyridine N-oxide the API string can use `On1ccccc1` without the charge pair. The builder requires a C₅N ring with six aromatic edges, three neighbors per ring atom and no substituent multiple bond. The O must have a single bond to the ring N and may also coordinate to the metal. The builder assigns N⁺–O⁻ and one unit of π demand to every ring atom. This also keeps the link between two such pyridine rings single. The WBO fit chooses the alternating bond positions. [KAZNII and related cases](results.md#pyridine-n-oxides) illustrate the rule.

Let $A$ be the set of aromatic bonds in the unsanitized raw CSD record. The [solver](../scripts/wbo.py) minimizes

$$
\sum_{(i,j)\in A}(b_{ij}-w_{ij})^2,
\qquad b_{ij}\in\{1,2\},
\qquad \sum_{j:(i,j)\in A} b_{ij}=r_i.
$$

Here $r_i$ is the required aromatic bond-order sum after fixed covalent contributions are removed. The builder obtains initial sums by Kekulizing a copy of the source, retrying with ordinary metal single contacts temporarily separated if needed. It discards the particular double-bond placement and updates the sums at coordinated π sites as described above. Each aromatic atom can require at most one additional unit beyond all single bonds. No fixed order enters the search.

The builder uses the converged `main` calculation when present and otherwise selects the first available cohort in lexical order. Direct assignment requires a WBO for every aromatic edge. Five inputs lacking such an observation went to inference (`missing_aromatic_wbo`). The aromatic fit leaves specified orders outside the search. The solver searches each connected component of residual valence demand exactly. It compares costs at the archived decimal precision and uses deterministic XYZ index order for exact ties. The record gives the squared error over aromatic edges only.

## Inferred assignments

Each of these 20,148 inputs has a converged g-xTB calculation. The original archive supplies 20,140 of them. Eight use [supplemental calculations](gxtb/supplemental.zip) on the original coordinates with the input charge and singlet convention. A converged run does not change the hydrogen screen.

| Relationship to the CSD record | IDs | Treatment |
| --- | ---: | --- |
| Mapped CSD, no recorded bond edits | 5,720 | Infer the missing atom states, H placement, donor direction or aromatic order as needed. |
| Mapped CSD, recorded bond edits | 8,163 | Record each changed order, removed contact and added connection between mapped atoms. |
| No usable raw API structure | 6,265 | Infer every edge and atom state from XYZ, input charge and WBOs. |

An empty edit list means the mapped atoms required no recorded bond edits. Hydrogen placement, formal charges or donor assignments can still require inference. The list omits routine conversions of an assigned metal bond to a directed contact and resolution of aromatic notation to single or double. It includes changes to a specified order during inference, aromatic metal contacts converted to type 9 and changed ligand orders. The `reason` field records the first reason for inference. Of the 20,148 records, 19,443 went through the integer solver. The remaining 705 received a local adjustment after a successful direct assignment (`ligand_state`).

### Candidate connections

Among the 13,883 inferred records with a CSD mapping, 11,819 use the standard mapper. For 2,064 the [relaxed mapper](../scripts/atom_mapping.py) searches the full heavy-atom pattern, then the ligand skeleton, allowing incomplete matches when needed. It ranks candidates by contact lengths, H placement and bond order. The search samples highly symmetric mappings. Index order breaks ties. It keeps the original XYZ atoms even when the source formula or bracket H counts disagree. The record identifies these discrepancies.

Let `r` be the interatomic distance divided by the sum of the RDKit covalent radii. When a mapped contact has `r > 1.55` and no supporting WBO of at least 0.10, the builder removes it. At the affected sites and across separated fragments, it considers short replacements with `r ≤ 1.30` and WBO at least 0.65. If a shared H loses a contact and has no measured bond left, a strong, short contact can replace its unmeasured parent. When two neighboring ring sites have lost their metal contacts, the remaining M–C single contact can also be replaced if it has no reported WBO, `r > 1.27` and a new C–C contact to a metal-bound carbon meets the same replacement thresholds. This accounts for a displaced ring that would otherwise appear connected by a single long M–C contact. If a replacement C–C bond connects to a formerly terminal carbonyl, its oxygen also enters the coordination search when `r ≤ 1.27` and its metal WBO is at least 0.10. When a fixed topology gives no feasible assignment, the second search admits additional short heavy-atom contacts at the same thresholds and allows removal of incompatible edges. This second search was needed for 20 inputs.

Without a raw CSD structure, each H initially attaches to the nearest heavy atom. For heavy atoms the candidate set includes pairs with `r ≤ 1.27` and WBO at least 0.30, lowered to 0.10 for a metal contact. It also includes pairs with `r ≤ 1.04`, raised to 1.08 at the metal. An isolated heavy atom gets a candidate partner minimizing `r − WBO`. The solver can omit redundant contacts. For a π ligand the builder groups adjacent carbon atoms with two or three nonmetal neighbors each, a candidate contact to the same metal and a shared C–C WBO of at least 1.10. It retains all metal contacts in the group as type 9, including weak internal contacts in an allyl ligand. This candidate rule applies only in the absence of a raw structure.

### Valence and charge

The [integer solver](../scripts/infer.py) uses binary choices for edge types and allowed ligand states. Covalent sums must match those states and all formal charges must sum to the input charge. The solver can consider a hydride donor in the intermediate assignment. The final representation gives every H one single bond and zero charge. The metal balances the ligand charges. The solver favors small formal charges and penalizes deviations from written nonzero ligand charges. It allows zero metal formal charge.

Direct and inferred assignments share the same final donor rules. With no API structure, the builder favors keeping measured contacts to N, O, P, S, As and Se and penalizes unsupported metal contacts to isolated carbon sites outside π groups. It represents a terminal CO as [C⁻]≡[O⁺]. It also assigns a triple bond to terminal C–N with WBO at least 2.0 when N has at most one other neighbor, connected by a single bond. The N is neutral in cyanide and positive in an isocyanide.

Within the chosen mapping and candidate set, the largest penalty is for the number of changed source bonds. At equal counts the solver favors retaining metal multiple bonds. It uses formal-charge costs and squared deviations from measured WBOs to choose among feasible assignments. A directed contact counts as one in that fit and zero toward covalent valence. Missing measurements contribute no numerical residual. The final aromatic fit fixes the selected valence sums and resolves measured aromatic positions using the same index tie rule as direct assignments. RDKit checks the graph, formal charges and absence of ligand radicals.

For example, YEKSOW and YEKSUC each contain a written M=O=Si sequence. The central O cannot take both double bonds under the allowed states. The solver selects M=O and O–Si. The SDF writes Si–O⁻→M and the metadata retain the assigned metal order of two. Each record lists the O–Si correction and the formal charges.

HETFER and NACPAI illustrate a different conflict. The API records contain a terminal CO and an η⁵ ring. In the XYZ, four ring contacts exceed the distance cutoff. The fifth is 3.475 or 3.412 Å from Ta, with no reported WBO. The corresponding carbon lies 1.495 or 1.498 Å from the carbonyl carbon with WBO near 0.97. The selected form connects those two carbons, assigns C=O and represents both C⁻→Ta and O→Ta. The [index](tables/inferred-assignments.csv) records the replacements and the change of the specified C≡O order. These side-on acyl assignments are inferred. GILYAB has a similar C,O contact pair. In FONJAT the inferred C5=C20=O4 segment has neutral C20 and O4 donors. In all four records the change to the original CO group is listed in the inference index.

### Local ligand assignments

The [ligand checks](../scripts/ligand_states.py) evaluate both direct and inferred solutions. A local adjustment to a direct solution goes straight into the inference index. An input that passed through the integer solver keeps its original reason for inference. In both cases `assignment.detail.ligand_states` lists the affected atoms. The builder balances the metal charge, fits any remaining aromatic positions at the selected valences and computes the edit list against the raw API record.

- **Terminal NO.** The only ligand neighbor of the N donor must be a terminal O without its own metal contact. For an M–N–O angle of at least 160°, an N–O distance strictly between 1.10 and 1.24 Å and an N–O WBO strictly between 1.25 and 2.25, the selected form is N≡O⁺ with neutral N. This convention can override the written N–O order. Each site must pass all three tests independently. Other sites keep the assignment from the preceding steps. A multiple metal order remains in `constraints.metal_multiples`. [Examples and interpretation](results.md#terminal-nitrosyls)
- **Conjugated donors without a CSD mapping.** A carbene between two doubly bonded positive N or S sites keeps the double bond with the higher WBO. The carbon carries −1 and only the double-bonded partner retains +1. For an O,O-bound β-diketonate with a positive central carbon between two carbonyls, the builder selects the monoanionic enolate with the lower WBO squared error.
- **Conjugated paths with or without a CSD mapping.** For a path X⁻–C=C–Y⁻ with X and Y each N or O, two outer WBOs of at least 1.55 and an inner WBO of at most 1.18 give X=C–C=Y.
- **Nitrite, nitro and iodine sites.** When two terminal N–O bonds have the same single or double order, the higher measured WBO receives the double bond. The single-bonded O carries −1. N is neutral in nitrite and positive in a nitro group. A triiodide chain with neutral ends and two single bonds has a central I⁻. The integer solver also allows six single bonds at I⁺. This retains all six I–O contacts in HERREB.
- **Individual paths.** The code lists the XYZ indices for the phenolates in ABISEL and ZEKFEE and the conjugated paths in AGUJOC, UDAHEN, GOSMOS, MALCAG, KOSZOH, EMEROD, KUJTOY, TURRIJ and WIWCEK. These assignments apply only to the listed sites. The [index](tables/inferred-assignments.csv) records the resulting orders and charges.

## Scope and limitations

One selected Lewis structure makes the dataset reproducible. Different atom mappings, allowed valence states or formal-charge costs can favor other structures. The graph alone cannot establish a unique physical charge distribution or resolve a spin ambiguity.

- **Connectivity.** The 524 inferred graphs with multiple connected components retain every XYZ atom. The `fragments` field in the [assignment index](tables/inferred-assignments.csv) gives the count.
- **WBO coverage.** Every retained ID has a converged calculation. Every written bond between nonmetal atoms has a reported WBO in the selected run. A measured WBO alone does not determine an integer order.
- **Unreported contacts.** Across 1,909 structures, the chosen calculation omits WBOs for 3,048 metal contacts (3,027 directed and 21 covalent single bonds). Of these structures, 1,066 are direct and 843 are inferred. The latter list these pairs under `assignment.unmeasured`. Treat missing WBOs as unknown.
- **Optimized geometry.** A structure can preserve the CSD connectivity even when the optimized XYZ favors a different interpretation. [GALZAU and VIDCOA](results.md#carbonyls-and-optimized-geometry) illustrate this limitation.
