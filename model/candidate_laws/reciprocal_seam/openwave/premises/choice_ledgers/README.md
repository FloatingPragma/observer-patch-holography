# Does an earlier requirement fix each choice that decides rows 01 and 30?

A row's outcome may turn only on choices that are forced or fixed by a requirement written independently of the row ([forced-or-chosen test](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test), the choice-ledger premise of the [row programme](../../ROW_PROGRAM.md#ten-open-premises-behind-the-rows)). Row 01 (charge quantization, `ow-01-charge-quantization`) turns on the gain of the [electric seam rule](../../../SPEC.md#electric-seams), the neutral reference, the charge table `(0, 1, 1, 1, 0, −3, −3)` and the balanced preparation. It feeds the flagship's region residue (`sec:whole-charge`, row "Region residue" of `tab:joins`) through [`SeamChargeContinuity.lean`](../../../../../../Lean/Screen/SeamChargeContinuity.lean) (`sourced_maxwell_solvable_iff`) and [`ReciprocalSeam.SeamGain.cuts_agree_iff`](SeamGain.lean): when every write keeps each owner's Gauss comparison balanced, every closed-cut observer reads the charge its region encloses, and after a strict birth and a booked transfer of the born unit past neutral spectators two disjoint receivers read (−1, 0) or (0, −1), never (−½, −½). Row 30 (Klein–Gordon, `ow-30-klein-gordon`) turns on the transverse winding `η` that sets the mass-frequency term on the periodic twelve-port array of [CELL_SPECTRUM.md](../../row_30/CELL_SPECTRUM.md). It feeds the flagship's [`thm:scalar-limit`](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1386) through the record's inverse-function bound (no Lean module): a receiver that reads the frequency of a released branch on its dimer clock and the longitudinal translation index finds `ω² = c²k² + ω0²`, and the premise asks what fixes `ω0`.

## The test

**Row 01.** Owner `a` (double end of a strict birth) and owner `b` (vacancy end) each compare their outward seam sum with their own charge reading, `G = DE − ρ`. Cut observers sum the outward readings around one owner or around `{a, b}`. After a booked route the near receiver reads the cut around `{a, b}` and the far receiver the cut around the stop. The strict write and every booked full exchange shift the oriented seam reading by `g` times the charge entering, for `g ∈ {1, ½, 0, 2}`; the specification sets `g = 1`. Declared by this test before any electric reading, except where a source is named:

- [`SeamGain.lean`](SeamGain.lean): one write with gain `g` on any finite owner graph, read by the owners and by cut observers.
- One cell: the executable's 30-seam cell with the [row 01 one-cell design](../../row_01/seam_field/DESIGN.md): double at port 0, vacancy at port 1, supplied `+e` at compensator port 5 with initial link −3 thirds, weak upper at release port 8; strict write on seam 0–1, booked exchange 1 → 8, then three source-free face steps `h = 1/3`.
- Complete Level 1 sphere of release `20261203-electric-seams-v1`, seed 2026120113, settled from the seed by the [Collider](https://github.com/muellerberndt/large-defect-collider) replay: 80 owners, 120 gateways, 105 enrolled seams, 3 strict, 102 quiet, 15 abstained. All three strict births run, `(a, b) = (1, 3), (10, 11), (25, 66)`.
- *Neutral spectators*: every other owner holds a vacancy (home load 0) or a weak upper, three colour stocks sit on the owners farthest from `a` outside every cut, and the field is calibrated `DE = ρ` on a spanning tree. The route is the shortest enrolled path from `a` avoiding `b` to the smallest-key owner 3 seams away.
- *Native spectators*: the archived native initial charges (column 5 of `electric.i8`) on every spectator, one exterior owner balancing the sphere, an exact solve of `Lφ = ρ`, and a route to the largest-key owner 3 seams away.
- Control that can fail: the same readers at `g = ½`, the case the row 01 record resolves as halves ([half-current arm](../../row_01/enclosing_stations.py)).
- Ledger runs vary one choice at a time: a constant charge `c` per owner, the table `Q = s(αT3 + Y) + tN`, the placement and form of the compensating charge, and a zero initial field without Gauss calibration.

**Row 30.** The record's array repeats owner 1431127786's mouths 0, 2, 8 on the two-owner tangent with every internal bond open. Modes have `v = 2π/3 + aη`, `u = π + v/2 + ak`, `a = 2π/N`, with `η` and `k + η/2` integers. The receivers of [CELL_READINGS.md](../../row_30/CELL_READINGS.md) read a released branch's frequency against the parked valley line on the dimer clock and the translation indices by a commissioned permutation. This test computes those readings from the record's exact spectral map `F = P/Q` ([`cell_spectrum.py`](../../row_30/cell_spectrum.py)) for every allowed winding, with energies taken as numerical roots of `F = ∓ρ`. Declared by this test before the run: `η ∈ {0, 1, 2, 3, 4, 6, −2}`, a fit of `ω² = c²k² + ω0²` on the two smallest allowed `k` with three more `k` held out, and `N = 48` to 1536. Controls: the record's cone bound on all allowed modes with `|k|, |η| ≤ 4` at `N = 384`, and the record's strip packet against the displacement each winding predicts.

## Result

**Row 01.** The Lean module proves `gauss_write` (a write changes owner `x`'s Gauss reading by `(g − 1)q([x = a] − [x = b])`), `endpoints_preserved_iff` and `all_owners_preserved_iff` (unchanged for every `q` exactly when `g = 1`), `one_endpoint_cut`, `both_endpoints_cut`, `gauss_cut` and `cuts_agree_iff` (from Gauss at every owner, every cut reads its enclosed charge after every write exactly when `g = 1`). It checks with warnings as errors, and its axioms are `propext`, `Classical.choice` and `Quot.sound`. Level 1 sphere with neutral spectators, identical at all three births, readings in `e` with their probabilities:

| Gain | Endpoint cuts `(a, b)` | Receivers (near, far) | Owners with `G ≠ 0` |
| --- | --- | --- | --- |
| 1 | (0, −1) ½, (−1, 0) ½ | (−1, 0) ½, (0, −1) ½ | none |
| ½ | (−½, −½) ½, (−1, 0) ½ | (−1, 0) ½, (−½, −½) ½ | two, ±½ |
| 0 | (−1, 0) with probability 1 | (−1, 0) with probability 1 | two, ±1 |
| 2 | (+1, −2) ½, (−1, 0) ½ | (−1, 0) ½, (+1, −2) ½ | two, ±1 |

The cut around `{a, b}` reads −1 at every gain. Whole units on every cut separate `g = ½` only; gains 0 and 2 give whole units, which on one branch differ from the enclosed charge by one unit. With native spectators the endpoint cuts are unchanged and the receivers read (−2, 0) ½ or (−1, −1) ½ at births (1, 3) and (10, 11), and (−⅔, 0) ½ or (⅓, −1) ½ at (25, 66), because the route moves spectator stocks; each equals its enclosed charge at `g = 1` and differs from it at `g = ½`. Mixed gains show what each reader tests: a strict write at ½ with exchanges at 1 halves the endpoint cuts only, and a strict write at 1 with exchanges at ½ halves the receivers only. On the one cell the release cut reads −1 on the charged branch at `g = 1` and −½, 0, −2 at `g = ½, 0, 2` against −1 enclosed; the three face steps leave every cut reading unchanged in every row.

Second method: the registered RER operations (`repair_terms`, `swap_term`, `ElectricField`) on the archived primary records give the same three births and agree with the Collider replay on all 48 branch readings, Gauss residuals included. The 12 gain-one copies equal the registered `ElectricField.compare` on all 105 seams. A field calibrated on another spanning tree (22 to 30 seams differ) or carrying an added unit circulation (5 to 10 seams differ) gives the same cut readings. The release's producer writes each booked reading as the prior seam value plus the transferred charge, so the 22 nonzero of its 28 archived booked-exchange readings show that the release ran gain one; they are no independent measurement of the gain. An independent recomputation sharing no code with the first two methods ([`sphere_coulomb.py`](sphere_coulomb.py): own parse of the archive, Coulomb calibration, another route rule) reproduces the endpoint and receiver readings, and every script reruns to byte-identical output.

| Piece and alternatives | What fixes it | Effect on the row | A6 finding |
| --- | --- | --- | --- |
| Seam gain `g`; 1, ½, 0, 2 | Requirement: RER issues #733 and #740, opened 2026-08-12; consistency proved in `SeamChargeContinuity.lean` (`f57b0c8eb`, 2026-08-26), before Reciprocal Seam was registered (`df6f9356a`, 2026-12-01) and before the first row 01 commit (`8d7ebb85f`, 2026-12-02). `endpoints_preserved_iff` and `cuts_agree_iff` return `g = 1` on every finite owner graph. | Only through integrality on OW-01 as worded: `g = ½` gives (−½, −½); `g = 0` and `g = 2` give whole units with no half pair, which the wording accepts. Each owner's Gauss comparison and every cut's comparison with its enclosed material reading reject every `g ≠ 1`. | Clears: the gain answers to the August requirement and not to the row. |
| Electric seam field written by charge transfer | Adopted during the row's work (`161baf823`, 2026-12-03; [row 01](../../row_01/README.md): "The row's one-cell design supplied that coupling"); the August programme asked for Maxwell-shaped dynamics with a sourced field (issue #733, 2026-08-12). | Yes: without it no cut reads a charge. | OPEN until the maintainers accept issue #733 as fixing it. |
| Neutral reference; `c = ½, 1, −⅓` per owner | The vacancy is the trivial representation (`Q = T3 + Y = 0`). The blank Level 1 sphere without a compensating reference admits a Gauss-consistent field only at `c = 0` (totals 120, 240, −80 thirds otherwise). | On an open aperture `c = ½` would give one-owner cuts ½ and −½. | Clears (forced). |
| Charge table; unit doubled, weak labels exchanged, `t = 3`, `Q = Y`, `t = 3/2`, `α = 3` | [`thm:hypercharge`](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1104) fixes `Y` up to normalization on a declared one-generation packet and takes `Q = T3 + Y` as an input (label since `98679e9f3`, 2026-03-09; in the gauge paper since `fed8e95b9`, 2026-10-28). `Q = T3 + Y` comes from the gauge paper's separately declared one-Higgs branch (`96df883b3`, 2026-07-12). The sign is free (`prop:conditional-matter-image`, up to simultaneous charge reversal). The map to the seven levels is the code's [`PORT_CHARGES`](../../../../../experiments/joined_seam/replay.py#L18) `= (0, 2, 2, 2, −3, −3, −6) = 6Y` (`dfd616d94`, 2026-12-01). The specification cites [`regional_moments.py`](../../row_01/regional_moments.py) (`45e501368`, 2026-12-02) for the table. | `Q = T3 + Y` against `Q = Y` decides whole units against halves: `Q = Y` gives (−½, −½) with probability 1 and `t = 3/2` gives (½, −½) or (−½, ½); the other tables give no half pair. The sweep shows sensitivity only. | Clears for the class: every source predates the row's work. The piece that decides halves against whole units is a declared premise, not a theorem. |
| Gauss calibration `G = 0` at the start | The same Gauss requirement at step zero. | A zero initial field reads transfers, endpoints (+1, −1) or (0, 0), with 16 owner residuals over the four terms. | Clears (forced). |
| Exterior charge totalling `+e` | Closed-carrier neutrality (`single_hopping_charge_solvable_iff_zero`, 2026-08-26). | Required for any calibrated field. | Clears (forced). |
| Placement and form of that charge, spanning tree, circulation, route, spectators | Declared by this test. | Placements (54, 59, 55), (28, 66, 4), (79, 78, 77) and one supplied `+e` give identical readings at all four gains; the spectators change the receivers only. | Harmless; state the preparation with every receiver reading. |

**Row 30.** At `N = 384`, from the record's map (valley `E* = 40.6046176983`, cone coefficient `s = 0.0028113373`, ten flat bands, `C = 51/21807104`):

| `η` | `ω` at the smallest allowed `k`, per exposure | Fitted `c/(s·a)` | Fitted `ω0/(s·a·√3/2)` |
| ---: | --- | ---: | ---: |
| 0 | 0 at `k = 0` | 0.99999 | 0 |
| 1 | 4.599989e−5 at `k = ½` | 0.99285 | 1.00236 |
| 2 | 8.004780e−5 at `k = 0` | 0.98565 | 2.00936 |
| 4 | 1.608268e−4 at `k = 0` | 0.97096 | 4.03707 |
| 6 | 2.423155e−4 at `k = 0` | 0.95592 | 6.08260 |
| −2 | 7.929514e−5 at `k = 0` | 1.01399 | 1.99046 |

Every allowed winding gives `ω² = c²k² + ω0²` with held-out misses at most 1.91e−4. The fitted speeds lie between 0.95592 and 1.01399 of `s·a`, the common leading-order limit of the record's bound, and `ω0` grows as `(√3/2)·s·a·|η|` to leading order, vanishing at `η = 0`. Rest-frequency ratios against `η = 2` approach integers: 2.0558 to 2.0023 for `η = 4` and 3.1494 to 3.0070 for `η = 6` from `N = 48` to 1536. The four held settings give 45,999.9, 80,047.8, 157,816.4 and 122,432.9 in `10⁻⁹` per exposure, each inside the record's forecast and both signed clock intervals, which come from its separate Bloch-matrix code (second method). Each signed energy of all 76 allowed modes with `|k|, |η| ≤ 4` lies inside the record's bound; `ω` departs from `s·a·√(k² + 3η²/4)` by at most 0.50 of the bound and 1.27% of `ω`. To leading order the frequency depends only on the two-dimensional offset from the valley and vanishes there, so the same frequencies fit a massless wave in two directions and massive branches in one. An independent recomputation from Bloch matrices built on the carrier graph reproduces `E*` and the four held frequencies.

The record's strip packet runs at transverse index 128 = `N/3`, that is `η = 0`: a group-velocity estimate gives 9.015 columns there against the record's expected 8.9824 and its reading +8.98428, and 8.694, 7.863 and 6.571 columns at `η = 2, 4, 6`. The propagation clause and the massive frequencies were read on different winding sectors. As a diagnostic of the computation, the closed Level 1 owner graph with congruent mouths has no zero adjacency eigenvalue; its smallest `|λ|` are 0.27389055 (×4), 0.61803399 (×8), 0.71353793 (×4) and 1 (×12), with non-integer ratios 2.2565, 2.605194 and 3.651093. In SPEC.md, the registered code, [PORT_GRAPH.md](../../row_30/PORT_GRAPH.md), the closed Level 1 owner graph and `thm:scalar-limit`, no record fixes the winding; other records were not searched. The settings `j = 0, ±2` entered with the row 30 work (`0abd2aae7`, `bbaba18d9`, 2026-12-04) and are set by the preparation's phase plates.

| Piece and alternatives | What fixes it | Effect on the row | A6 finding |
| --- | --- | --- | --- |
| Allowed set `η ∈ ℤ`, `k + η/2 ∈ ℤ` and the rest-frequency ratios | The period `N` with `3 \| N`, an apparatus setting of the record. | The relation's form holds for every member, zero included. | Harmless for the form. |
| Which `η` a preparation populates (`j = 0, ±2` in the record) | Phase plates, introduced with the row's work; no selection record. | `ω0` vanishes at `η = 0` and grows with `\|η\|`. | FAIL for `ω0` as an output of the law on this array. |
| Which screen direction counts as transverse | No record. | Yes: the record's bound puts every mode on one gapless two-dimensional cone to leading order, so the same frequencies read as a massless two-dimensional cone or as massive one-dimensional branches. | OPEN: the deciding record is a ruler-and-bearing reading. |
| Period, mouth triple, equal lengths, exposure, energy window | Apparatus of the record. | They scale `a = 2π/N` and select no mass term. | Belong in the cell's text. |

## Scope

Row 01: established on its construction and domain for the gain, the neutral reference, the Gauss calibration and the exterior charge, each fixed by the August 2026 Gauss requirement; established for the charge table through the gauge paper's declared one-Higgs branch and the code's dated hypercharge table; not yet shown for the electric seam field itself, adopted during the row's work, until issue #733 is accepted as its requirement. Domain: the gain on every finite owner graph, applied term by term to the registered strict write; the sweep on one cell and on the three strict births of the complete Level 1 sphere at four gains, for the strict write and the booked full exchange; the table against six alternative tables. The test leaves the platform review's reason for row 01 untouched ("The loads are integers by the carrier's definition and the current is an integer by its formula"). A cut-only reader passes OW-01 at `g = 0` with a field that does not follow the material; the Gauss comparison makes the cut charge the material's charge. Strongest alternative reading: at gain one every cut reads the declared table through a calibration the preparation imposes, so integrality is a property of the declared table and electroweak branch and not of a run. An absolute charge reading of the weak pair that fixes the additive shift without assigning −1 and 0 to calibration references would exclude it.

Row 30: the records leave a massless two-dimensional cone and massive one-dimensional branches indistinguishable on the record's array (lowest conical pair, `N = 48` to 1536). The period forces the allowed set and its integer ratios; the preparation chooses the member and the apparatus chooses the period. The record's packet code with tilted templates was not rerun, so the `η ≠ 0` displacements are group-velocity estimates. Strongest alternative reading: the transverse index is a compact internal register, as in the programmed scalar whose compact private register is apparatus, and the massive branches are its levels selected by the phase plates. A ruler-and-bearing record of the transverse displacement of a packet prepared at `η = 2` separates the two: nonzero drift on a two-dimensional cone, none for an internal register.

## Rows

| Row | What this result changes | Deciding record |
| --- | --- | --- |
| 01 | The gain, neutral reference, Gauss calibration and exterior charge clear the forced-or-chosen test through the August 2026 requirement; the charge table clears for its class through dated declared sources. That the electric seam field answers to an earlier requirement is not yet shown. | The maintainers' acceptance of issue #733 as the requirement for the electric seam field; for integrality itself, an absolute charge reading of the weak pair free of calibration references. |
| 30 | `ω² = c²k² + ω0²` holds for every winding to leading order; `ω0` is the winding the preparation chose (A6 FAIL for `ω0` as an output of the law on this array), and the same frequencies fit a massless two-dimensional cone. | A named observer's ruler-and-bearing record of the transverse displacement of a packet prepared at `η = 2`, or a law-supplied compact transverse direction with a selection rule for its order dated before the row's target. |

## Reproduce

Run from the RER root with the packages of `requirements.txt`, and set `archive` to the `observations` folder of release `20261203-electric-seams-v1` ([run guide](../../../RUNS.md#local-data-and-collider)). The Collider script takes its checkout as an optional argument (default: `large-defect-collider` beside the RER checkout). Each script writes its JSON beside itself, with the release, the seed and the digests of its inputs.

```sh
d=model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers
node $d/gain_sweep_ldc.mjs
python3 -B $d/gain_sweep_rer.py --archive "$archive"
python3 -B $d/compare_methods.py
python3 -B $d/sphere_coulomb.py --archive "$archive"
python3 -B $d/ledger_row01.py --archive "$archive"
python3 -B $d/row30_winding.py
python3 -B $d/row30_sphere_levels.py --archive "$archive"
(cd Lean && lake env lean -DwarningAsError=true ../$d/SeamGain.lean)
```

| Input | SHA-256 |
| --- | --- |
| Level 1 `manifest.json` | `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` |
| Level 1 `neighbors.u32` | `b7a1ad4779a0b600253d398703626c3da3654f3cbd24b0d8df2d2f70d7b7b808` |
| Level 1 `reverse.u8` | `466ee738c4cc132183db6445ac4e5ca4850022f0e4cdee7f230731dfa7334674` |
| Level 1 `rows.u8` | `01741517ec180547959f4bcc4a11a32a1be2b951f77296aede5186b8bbe28d8a` |
| Level 1 `electric.i8` | `800c8dcfd295d4d563499861cc39a1fa1d01b77475a44a7733d1ef97a9299b9a` |
| Level 202 radius-7,904 `manifest.json`, source of the array's mouths | `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` |
| Collider `docs/LSS/native-settlement.js` | `7bd692b9b90cf0adfe6db1a13e312921e8e8742a1aa9a33de92792a05780b56c` |
| Collider `docs/LSS/electric-field.js` | `6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6` |
| Collider `docs/LSS/engine/lss.wasm` | `a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0` |
| `row_30/cell_spectrum.py` | `155b0e094cbc001c00a039206e46280f174aadc52ed881951732e46c180ed15b` |
| `row_30/cell-readings.json` | `0d821754ce186a60ea8241fb6b5b5c11bb45011fa7c9a66554e9fd328616e3cc` |
