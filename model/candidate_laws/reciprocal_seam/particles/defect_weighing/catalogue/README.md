# Which defect records can we use to infer mass?

The current Reciprocal Seam catalogues refer to release `20261203-electric-seams-v1`. On all three Level 202 cuts the signed discovery and three-birth assay verify against the released key, the mounted run and catalogue manifests agree with the excitation indices, and the indices distributed with the player are byte-identical to the research copies. For radius 7,904 the player's indexed data, shard digests, field descriptions and list of unmeasured properties also match the mounted catalogue. The numbering of a component is local to its acquisition. Join by release, run, component, incident native endpoints, slots, formation rank and actual booked receiver. [Checks and reproduction](check.py) · [Hashes and named source records](receipt.json)

| Radius | Complete formations | Signed structural classes | Distinct third deliveries | Truncated components outside complete census |
|---:|---:|---:|---:|---:|
| 2,582 | 391,354 | 35 | 54,765 | 900 |
| 3,000 | 528,330 | 38 | 74,020 | 1,037 |
| 7,904 | 3,668,264 | 68 | 514,581 | 2,590 |

These are nested acquisitions. The largest catalogue has 93,721,681 reporting owners and 4,007,686 strict links in its complete formations. Its explicitly missing measurements are whole-footprint rest energy, guide inertia, binding energy and particle identity. Historical data that weigh a newly prepared lower stock or a composite on a commissioned guide require their original instrument and source identity. An address match across runs alone cannot transfer such a measurement to an electric formation. [Current census](../../../openwave/flux_settling_20261203/excitation_catalogue/README.md) · [Historical catalogue balances and scope](../../CATALOGUE_WEIGHING.md)

## Which records persist across the cuts?

Use the [signed graph comparisons and journal checks](cut_scope.json) to decide what a larger cut contains. All three cuts use seed 2026120202, shot 0, the same native address base and observer 0 at offset 1597151118. The release compares the full 48-byte material and 8-byte electric records for each smaller reporting owner, plus the addresses, material ports, reciprocal slots and every present peer for the buffered region. The check authenticates those comparisons and their input digests. It independently decodes each journal and compares the native origin, first arrival version on observer 0’s record, port and load. The version orders that observer’s records.

| Smaller → larger radius | Unchanged reporting rows | Retained origins on observer 0’s prefix | Additional formed owners entering complete footprints |
| --- | ---: | ---: | ---: |
| 2,582 → 3,000 | 10,003,960 | 9,710,871 | 1,595 of 1,595 |
| 3,000 → 7,904 | 13,504,501 | 13,113,716 | 1,864 of 1,864 |

The boundary conclusion follows from the owner accounting. Each reporting formed owner occurs exactly once among complete endpoints and additional stations. The smaller reporting rows persist, and the two successive lists of additional stations have empty intersection. Owners are counted individually. A truncated component can acquire more seams as the boundary moves.

The halos include unread slots. For instance, at radius 3,000 the observer at offset 1610588237 lacks a peer at slot 1. On the larger cut that observer and 1610588239 report a strict repair and zero electric transfer at slots 1 and 0. [Larger-cut record](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044831764712). A missing reading and a recorded zero make different claims.

Use radius 7,904 once for a census of complete footprints. Match smaller footprints by the minimum native directed gateway, obtained by subtracting the radius times 10¹⁰ from the component ID. Compare signed face signatures across cuts. Class numbers and frequencies are local to each cut. The separate 3,000-step face-field measurement belongs to radius 3,000. No journal here certifies closure of observer 0’s history.

Run `python3 -B cut_scope.py --verify` with the mounted archive and adjacent Collider checkout. [Reader](cut_scope.py) · [Native graph comparison](../../../cloud/verify_slice_graph.py) · [Collider catalogue](https://ldc.floatingpragma.ai/catalogue.html#about)

## Electric energy relative to a specified reference

Two neighbours at each strict contact can compare opposite signed electric readings. On this released primary preparation, let Δq be one endpoint's change of sharp charge from its initial to its settled reading, expressed in thirds of e. The native contact book and the opposite endpoint supply independent checks of which contact carried the transfer. On a contact referenced to zero incoming electric field, charge balance gives a signed primary flux F = Δq with the catalogue's orientation. The opposite convention reverses both signs. On this law the electric-energy contribution of that link in field units is F²/18. In this preparation F is −3, 0 or +3. For a single defect or a group D whose participating contacts are counted once, its measured strict-link contribution therefore satisfies

$$U_{\mathrm{strict}}(D) = \frac1{18}\sum_{e\in D}(\Delta q_e)^2
= \frac12\,\#\{e\in D : \Delta q_e\ne0\}.$$

The release records **changes from the prepared seam value**. It supplies no absolute balanced initialization. The sum gives the energy of the change field, with zero as the reference for that field. For an opening flux $F_0$ and increment $d$ in thirds of e, the change in the quadratic energy of the full field is $(2 F_0 d + d^2)/18$. An observed $d=3$ gives ½ on this meter. The full change would be ½ at $F_0=0$ and −½ at $F_0=-3$. The same observed transfer allows both calculations. [Archive convention](../../../electric_archive.py)

Physical rest energy also requires an operationally fixed vacuum and measurements of field energy outside the strict links, material, binding and any reversible support work for the same excitation. [Electric energy meter and independent potential calculation](../../../openwave/experiments/charge_turn_collision/check.py)

I checked the first and last radius-7,904 detail shards, chosen by ordinal before deciding success. The first part had 8,939 links in 8,192 footprints, 685 containing multiple links. The held last part had 7,014 links in 6,440 footprints, 525 containing multiple links. All 15,953 pairs of signed endpoint flux readings agreed with the endpoint charge changes. The numbers of responding links were 4,480 and 3,533 respectively. The check uses different recorded columns from the same simulation. The two witness pairs below were also verified directly against their eight-byte electric rows and source-offset files. [Bounded replay receipt](receipt.json)

## What “repair effort and entropy” identify in this catalogue

The site-work column counts strict edges. The bond-work column sums the recorded half-gap entries. The endpoint load-entropy drop is −ln 2 for each complete footprint as entered by the builder. The ordered seam-load drop is minus the binary entropy of its two sign frequencies. “Information bits” is the negative base-two logarithm of the signed structural class's census fraction. The empirical signed entropy instead uses measured lower and upper outcomes, and is unavailable without those outcomes. Class rarity changes with the catalogue population. Thermodynamic entropy at a measured temperature, dissipated cycle heat and reversible preparation work require separate observer comparisons. These distinctions follow directly from the builder and were checked on the bounded shards. [Construction of the columns](https://github.com/muellerberndt/large-defect-collider/blob/705074094c26421ea9d297439f2aff01977b05b4/science/electric_catalogue/build.py)

The first shard has 98 one-seam, lower-only, corrected-Z deliveries whose source also carries sharp charge −e on the matched electric preparation. Seventy-two share the same class, site work (one), bond work (one half-gap), endpoint and ordered load entropies, empirical sign entropy, class surprisal and a fully compared receiver. Their electric link meters divide **34 to 38** between one-half and zero electric units. The results also identify a measurable distinction missing from those common totals. In the responding case the issuing owner changed from 0 to −e, and in the quiet case it already carried −e. The three sampled observer addresses in each example are offsets from the catalogue's explicitly recorded native base.

| Component | Source, partner, receiver | Issuer's initial → settled charge | Source, peer flux in thirds | Strict-link field energy |
|---|---|---|---|---:|
| 79044077660776 | 1359220258, 1359220270, 1359220259 | 0 → −e | −3, +3 | ½ |
| 79044077657998 | 1359219332, 1359220040, 1359219335 | −e → −e | 0, 0 | 0 |

This finite counterexample excludes a universal rule that predicts the **strict-link electric contribution** from those common work/entropy/charge values alone. Other material or reservoir terms could compensate it in a whole-system mass comparison. The matched lower-Z and electric samples belong to separate calibrated cohorts at each named source. They give a source crosswalk rather than a claim about simultaneous incompatible measurements on one particle.

## Protection and individual species

The register's `topology_status` describes contour coverage: `screen_compared`, `coverage_partial` or `no_delivery`. It does not certify topological protection of a massive rest excitation. The catalogue can test explicit candidates for a protected reading. In the radius-7,904 census the source contour was marked and the receiver's registered faces were quiet on 12,162 of 514,581 deliveries. A conserved charge or a different dressed defect can still be carried in those cases. Conversely, equal contour signs do not alone establish custody of a unique excitation. A useful mass training target would use a protected charge or winding *tracked across the same weighing process*, a reading labelling the species independently of mass, and a separately measured resting or recoil energy with the grouping and boundaries unchanged. The current prepared quark-like charge/colour channels and lepton-like lower weak weights admit several physical flavour names. [Current identity audit](https://github.com/muellerberndt/large-defect-collider/blob/705074094c26421ea9d297439f2aff01977b05b4/science/electric_catalogue/IDENTIFICATION.md) · [Charge and signed-rim tests](../../../openwave/row_01/topology_closeout/README.md)

Run `python3 -B check.py --verify` with My Passport mounted and Python's cryptography package available.

## Sending the shortlisted sources through the Collider

We ran the released native Collider on **all four** top-ranked lower weak-Z sources and on the representative charge-compatible pair of paths selected by the quark-rim search. We also regenerated the official two-hop and rim-transfer receipts byte-for-byte from the mounted run. The independent WebAssembly reader verified 168 route/coin/arm replays on 14 disjoint source charts. A second native reader reproduced the archived rim counts and the two independently gated receiver panels. The candidate-specific run used the archived addresses and flux conditions for each branch, matched fresh preparations, withheld exchange, ordinary repair, and an inverse. The sources were selected from the existing ranking before inspecting these energies. [Candidate replay](candidate_replay.py) · [Readings and input hashes](candidate_replay.json)

The historical lower weak-Z outcome selects an independent cohort from the sharp electric preparation. Three of the four tied issuers actually carry −e in the sharp preparation. In the other case the partner carries it. Every footprint's endpoint load-entropy change is −ln 2, and its ordered seam-load and empirical sign entropies are zero. One comparison distinguishes which of the recorded electric energies accompanies **making** the source, and another distinguishes what happens when it is **moved**. All entries below use the law's field energy units. The booked-link entry refers to a fresh gate initially reading zero.

| Component ID | Settled issuer charge | Site gaps, bond half-gaps, whole footprint | Change-field energy U at issuer's birth link | Change-field energy U on all footprint links | Booked-link energy after sending, withhold/ordinary |
|---|---:|---:|---:|---:|---:|
| 79044312035368 | 0 | 1, 3 | ½ | ½ | 0, 0/0 |
| 79044382025234 | −e | 2, 3 | 0 | ½ | ½, 0/0 |
| 79044422312126 | −e | 1, 2 | 0 | 0 | ½, 0/0 |
| 79044641276783 | −e | 1, 1 | ½ | ½ | ½, 0/0 |

On the first charged source, rows 25873610 and 25922509 book zero birth flux, and a second strict pair elsewhere in the same formation accounts for the full ½. The charged second and third sources give the same transport-energy contrast even though their one-link formations originally stored different energies. The receiver's independent vacancy probe detects the arrival in all four exchange arms, including the neutral one, and detects vacancy in every matched withheld and ordinary arm. Every inverse restores the stock and both facing flux readings. On 79044641276783 an additional quiet aperture supports the commissioned second hop. The final site receives −e, both outward links read +3 thirds, and the two vacancy-probe probabilities are 1 and 0 for the first and second receivers. The two-link field energy on this route is 1; on its first hop it was ½. This is a directly measured dependence on route length for the *same* carrier.

The six-station rim 79044077650042 supplies both published charge-compatible paths. The lower three stations, rows 40, 228 and 248, total −e/3. The upper three, rows 52, 20 and 200, total +2e/3. All four edges internal to either three-station path read zero primary field energy. Of the two crossing edges, rows 52–40 carry the entire **½**, while rows 248–200 carry zero. Each side sees the same crossing contact with opposite sign. The six rim electrodes count it once. Attributing it independently and in full to each triad would double-count it. The catalogue's −ln 2 endpoint load-entropy change and one gap of site work belong to the original strict formation; the two rim walks have no separately measured thermodynamic entropy. The ordinary gate and withheld exit leave the receiver at row 251 neutral. Exchanging the lower path's outer member at row 248 gives that receiver +e/3, an outgoing pointer of −1 third and an exit-link electric energy of **1/18**. The upper path stays unchanged through two further ordinary sweeps. All 162 compatible basis and service-order settings per arm give this result. The released protocol's inverse restores the opening charges and fields. This measures a movable constituent of the lower triad. Independent binding, rest or flavour measurements of the complete upper and lower paths remain open.

For these exact sources the compared meters establish receipt, charge, controllable exchange and partial electric energy. Neither the signed catalogue nor these replay instruments give an independently weighed thermal reservoir, a released probe's separation, a calibrated proper-clock rate or a light-return change for these preparations. The finite construction already used on a different six-owner source makes the next measurement precise. Bind each zero or nonzero formation to a common-enclosure measurement of material, electric and support contributions, then use an independently calibrated clock/beam or shell response, with the source withheld or reversed. Alternatively prove a same-law implication from the measured complete source to those named receivers. A field-free gate in the table is a successful electrical blank; it gives no upper bound on gravitational mass. [Existing source-to-geometry implications and their tested preparations](../README.md)

To rerun the candidate-specific comparison with the mounted archive and the release binary, execute `python3 -B candidate_replay.py --verify` here. The two complete released panels and independent readers have their own reproduction commands. [Released tools and checks](https://github.com/muellerberndt/large-defect-collider/blob/705074094c26421ea9d297439f2aff01977b05b4/science/electric_catalogue/RANKING.md#reproduce-this-round)

## Whole-catalogue weighing register

For any complete component in the three current cuts, the lookup returns the zero-reference electric energy calculated from its strict-link changes, its run and shard hashes, and separate entries for whole rest mass and active gravitational mass. Both mass entries are null where these formation records do not determine a value. The lookup checks the content hashes against the signed discovery and matches the charge changes to the stored electric readings at both ends of every included link. It rejects unknown IDs in the selected acquisition. The primary field reference and inclusion of each strict link once are specified above. [Lookup and full verification](register.py) · [Histograms for every structural class](register.json)

| Radius | Complete formations | Reciprocal links checked | Formations at zero primary strict-link energy | At ½ field unit | Classes spanning several energies |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2,582 | 391,354 | 427,361 | 187,020 | 195,244 | 23 of 35 |
| 3,000 | 528,330 | 576,998 | 252,569 | 263,520 | 26 of 38 |
| 7,904 | 3,668,264 | 4,007,686 | 1,755,213 | 1,828,611 | 50 of 68 |

On the largest cut two formations reach the largest observed strict-link contribution of 3 field units. Each zero above means that every strict link recorded zero primary transfer. The observations leave open the material, surrounding field, binding and support contributions of those formations. Assigning a known particle mass to every component of a given class would ignore variations these same observers can resolve.

From this directory, run the following with the current LDC checkout next to RER and the archive mounted.

```sh
python3 -B register.py --lookup level202-r7904 79044382025234
python3 -B register.py --verify
```

### Does one shape fix the electric energy?

In the first 8,192 complete footprints of the radius-7,904 catalogue, seven two-seam paths with a marked interior face have one third-receiver delivery with complete contour coverage and a lower Z reading. All seven fall in signed class 2. Their site and bond meters assign two gaps and three half-gaps respectively. The zero-reference meter gives 0 for two footprints, ½ for four and 1 for one.

Three of these paths also agree on the contour comparison (`shared_only`) and the settled issuer charge (−e on the separate sharp preparation). Here are the first-facing readings in order of increasing native endpoint offset. Each reciprocal peer recorded the opposite change. The three paths exhaust the energies possible on two strict seams in this release.

| Footprint | Issuer offset | Receiver offset | First ends in thirds of e | U in field units |
| --- | ---: | ---: | --- | ---: |
| [79044080555326](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044080555326) | 1360185108 | 1360185111 | 0, 0 | 0 |
| [79044080132485](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044080132485) | 1360044161 | 1360044163 | −3, 0 | ½ |
| [79044077652688](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044077652688) | 1359217562 | 1359217563 | −3, +3 | 1 |

This comparison distinguishes the electric contribution even when a structural label, both work assignments and the receiver readings above agree. It gives no ordering of rest masses. The selection is a finite counterexample to a unique assignment from those readings. Frequencies for the entire cut require the [full catalogue comparison](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&seams=2).

Run `python3 -B matched_paths.py --verify` here to check the [endpoint and receiver records](matched_paths.json) against the [signed shard](matched_paths.py). The acquisition manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
