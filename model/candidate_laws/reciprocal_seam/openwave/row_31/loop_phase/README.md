# Rows 31 and 05 · the phase of a carried charge from the flux of a face

**The record proposes Open for row 31 and Open for row 05. Expected OpenWave mark: 🚧 for both.** The pre-registered experiment passes every criterion: on the declared construction of the [specification](../../../SPEC.md#declared-construction) a stock carried once around a face returns with the phase "charge times the flux that the face reads, over `κ`", and a neutral stock returns with none. The pass discharges one premise of both chains for a carried charge, conditional on declarations. It shows no level, no bound state, no dipole and no precession, so it is a part of neither row's observable. An independent audit decides the grades.

Law: Reciprocal Seam, release `20261203-electric-seams-v1`, run manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`, Level 1 archive `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`. [Pre-registration](prereg.json) · [script](loop_phase.py) · [receipt](loop-phase.json) · [tests](test_loop_phase.py) · sheets of [row 31](../../solutions/row_31.md) and [row 05](../../solutions/row_05.md) · [audit of 10 December](../../AUDIT_20261210.md), which read neither row.

## Question

The two sheets name one minimal experiment, E31-A and E05a: a source S sets the flux of one face to three values, a preparer P holds one stock in two alternatives (carried once around the face by booked full exchanges, or parked), and a reader R recombines them. Does R's reading move with the value that S set, in proportion to the charge of the stock? The [exact test of the premise](../../premises/seam_field_on_matter/README.md) ran this with the face step at unit weight and read one value at the three settings. Its replay in a scratch copy reproduces [`interference.json`](../../premises/seam_field_on_matter/interference.json) byte for byte. The carried charge on the declared construction was the unrun comparison.

## What the records show, clause by clause

**Row 31.** Test: "hydrogen-like discrete levels from standing waves". Requirement ([OW-31](../../../../../evaluation/openwave_criteria.json)): "Observe standing-wave bound levels with a hydrogen-like spectrum, including characteristic spacings."

| Clause, as readings of named observers | Record | Finding |
| --- | --- | --- |
| An owner reads a discrete set of lines of one stock on its own clock | [Resonance on one cell](../../experiments/cell_resonance/README.md): owner O reads six lines of a port-zero load from 33 pulses of its own hand | The lines are the level differences of the registered one-cell generator. With ports 1 and 2 disconnected O reads nine other lines. Under the registered material operations no matter record depends on a sharp incident field word, and the port pulses take no seam or face input by their signatures ([premise test](../../premises/seam_field_on_matter/README.md), statement (i) and scope). The six lines are the same beside every source and at every flux. The discreteness is the spectrum of a generator that the specification writes, and it does not depend on a property the row names. |
| The lines belong to a charge bound to a source | None on this release | No native operation moves a settled single ([free body](../../premises/free_body/README.md)). On the declared construction static strict pairs read each other's field and no charge moves. The one level "by contact" of the sheet's link 8 has the counts of the [capture record](../../row_02/pair_inertia/CAPTURE.md): booked 18-port rings with a commissioned source at an archived Collider revision, a binding by exchange contact that involves no seam value. |
| Their spacings stand in the hydrogen ratios, with a threshold | None | The sheet predicts the surface value 0.687 against 27/32 on the declared construction. Unrun, and blocked by the clause above. |
| Standing waves: receivers count nodes | None | |
| Premise (link 4): the phase of a carried charge follows the seam value or the enclosed flux | This record | Holds on the declared construction. One value at three settings under the registered operations with the face step at unit weight. |

**Row 05.** Test: "intrinsic magnetostatics: a stationary state sources a static dipole B from internal circulation, g ≈ 2; dipole Larmor response". The words "from internal circulation" name a mechanism that the maintainers' answer does not require.

| Clause, as readings of named observers | Record | Finding |
| --- | --- | --- |
| Receivers around a resting charge read a static dipole pattern of face values | [Row 5](../../row_05/README.md), replayed for this record with identical output: the exterior seam reads 0, −1/27, −28/243, −427/2187, −4226/19683 on five source-free waits. Lean [`repeated_contribution_zero`](../../row_05/StationarySource.lean) | Adverse on its domain: three equal successive magnetic contributions on source-free waits are zero on every finite chart, for the step at unit weight. The response of the resting charge changes at every wait. On the declared construction the mean field follows the same classical step, so the replayed readings are the same there. |
| g near two: two rates of one excitation on one clock | None | Neither rate exists. This record reads one loop phase at one record of a changing field, and no rate. |
| Dipole Larmor response: a two-valued record of a resting charge precesses at a rate proportional to the face value | None | Registered operations: 49 material inputs return the same records at two fluxes ([row 5](../../row_05/README.md#exact-records)). Declared construction: the parked stock is the reference alternative of this experiment and acquires no phase from the face value; the neutral stock reads the null at every setting; a strict pair at rest reads the electric reading of its own seam ([strict pairs in the field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)), the term that design D3 below reads on a crossing. A face value enters only for a stock that is carried around the face. A two-valued record at fixed charge that turns with the observer's directions is open ([sky turn](../../experiments/sky_turn/README.md)). |
| Premise (link 5): the commutator hypothesis of [`pauliSquare`](../../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean#L173), a loop phase of q times the face value | This record | Holds on the declared construction for booked transports. |

## The experiment

**Construction.** The declared construction of the specification: the face chart with area weights (c2), one field step per comparison round (c3), the quantization with the bracket `{E_s, Φ_f} = C_sf`, the action unit `κ = 18` and the seam-local electric factor (c4), the vacuum of the conserved quadratic form (c5), step `h = 1/3`. Three declarations of this test complete it. T1: a booked full exchange displaces its seam reading by the registered shift of `swap_term`, the operator that the Collider's pair-field instrument assigns to the moved word of a strict birth. T2: the sharp word that S installs is the mean of a displaced vacuum. T3: R leaves every seam and face register unread, the convention of the registered terminal reader.

**Carriers.** One twelve-port cell with 30 seams and 20 triangular faces at unit weight, the chart of row 5, with face (0, 1, 7). The complete Level 1 sphere of seed 2026120113 with the c2 chart: 80 owners, 105 seams, 27 faces, four bridge seams (0-16, 12-16, 17-19, 45-65), eleven faces of six corners. The route (1, 18, 28, 66, 25) of the premise test bounds one face of that chart, of area 5/6.

**Observers and readings.** S adds k units of e circulating around the face to a declared base word, k = +1, 0, −1, and waits one field step. The face reads its flux and the two ends of each seam read its signed value at the record at which P starts: exact rationals. P holds one stock under a commissioned control bit: a lower weak single (charge −3 thirds), an upper weak single (charge 0) or a colour single (charge +1 third), with the same incident word. R records one bit in phase, `p = (1 + V cos θ)/2`, and one in quadrature, `p_q = (1 − V sin θ)/2`, where `V e^{iθ}` is the overlap of the field states of the two alternatives. Record counts order the comparisons and time nothing.

**Designs.** D2 prompt: the exchanges of the loop lie inside the record at which P starts. D2 calendar: one field step before the first exchange and one between consecutive exchanges, the calendar of the premise test. D3: the stock crosses one seam at once or one field step later (cell seam 1-7, Level 1 seam 0-3, which borders two faces of the c2 chart).

**Method.** The phase is exact: `κθ` is a rational number from the Weyl relations of c4 and the response of the field step to each exchange. The visibility `V` is the vacuum expectation of the displacement that separates the two alternatives, in double precision. Second method: brute force on two hand-made charts with three faces, in truncated Fock spaces of two local oscillators with 40 levels each, with the step, the displacements and the charge-sector phases as explicit matrices.

## Result

D2 prompt, the three settings forward / blank / reverse. `κθ` equals the charge times the flux of the enclosed face in every line.

| Carrier | Stock | Flux of the face (thirds) | `κθ` | `θ` (rad) | `V` | In phase | Quadrature |
| --- | --- | --- | --- | --- | ---: | --- | --- |
| Cell, face (0, 1, 7) | lower weak single | −4 / −1 / 2 | 12 / 3 / −6 | 0.6667 / 0.1667 / −0.3333 | 0.8074 | 0.8173 / 0.8981 / 0.8815 | 0.2504 / 0.4330 / 0.6321 |
| | upper weak single | −4 / −1 / 2 | 0 / 0 / 0 | 0 / 0 / 0 | 1 | 1 / 1 / 1 | 1/2 / 1/2 / 1/2 |
| | colour single | −4 / −1 / 2 | −4 / −1 / 2 | −0.2222 / −0.0556 / 0.1111 | 0.9765 | 0.9762 / 0.9875 / 0.9852 | 0.6076 / 0.5271 / 0.4459 |
| Level 1, route (1, 18, 28, 66, 25) | lower weak single | 4 / −1 / −6 | −12 / 3 / 18 | −0.6667 / 0.1667 / 1.0000 | 0.7589 | 0.7982 / 0.8742 / 0.7050 | 0.7347 / 0.4370 / 0.1807 |
| | upper weak single | 4 / −1 / −6 | 0 / 0 / 0 | 0 / 0 / 0 | 1 | 1 / 1 / 1 | 1/2 / 1/2 / 1/2 |
| | colour single | 4 / −1 / −6 | 4 / −1 / −6 | 0.2222 / −0.0556 / −0.3333 | 0.9698 | 0.9730 / 0.9842 / 0.9582 | 0.3931 / 0.5269 / 0.6587 |

The flux at the blank setting, −1, comes from the herald word of the parked single on a seam of the face. With the face step at unit weight the same three programs on the cell read 1/2, 1/2 at the three settings for the lower weak single and the colour single, and 1, 1/2 for the upper weak single.

| Criterion (fixed before the run) | Outcome |
| --- | --- |
| A1. The quadrature readings at forward and reverse differ by at least 0.01 (D2 prompt, lower weak single) | Met: they differ by 0.3817 on the cell and by 0.5540 on Level 1. |
| A2. `κ(θ(k) − θ(0)) = w q (Φ_f(k) − Φ_f(0))` exactly, with `w = +1` for travel in the sense of the face; the seam owners' running sums give the same number | Met: ±9 on the cell and ∓15 on Level 1 for the lower weak single, equal as rationals on both routes. `w = +1` on both carriers. |
| A3. The neutral stock reads exactly 1 and 1/2 with `V = 1` in every design; the colour single has −1/3 of the phase differences of the lower weak single | Met: ∓3 against ±9 on the cell, ±5 against ∓15 on Level 1. |
| A4. D3: `κ(θ(k) − θ(0)) = −q h (E_s(k) − E_s(0))`, the value of `exchange_action_difference` in the registered orientation ([`action-sign.json`](../../premises/seam_field_on_matter/action-sign.json)) | Met: ±5/3 on cell seam 1-7 (seam readings ±5/3) and ±481/174 on Level 1 seam 0-3 (seam readings ±481/174), with `V` = 0.9843 and 0.9951. |
| A5. Reversal symmetry of the phase differences, and one `V` at the three settings, in every design | Met. |
| A6. Closed form against brute force on the three-face chart, every reading within 10⁻⁶ | Met: largest deviation 1.3 × 10⁻¹⁵ (27 comparisons of two readings each), vacuum residual under one step 1.3 × 10⁻¹⁰. |

D2 calendar reads a dependence on the setting with other numbers. On the cell the forward setting moves `κθ` by 2749/243 (11.3128) against 9 for the prompt loop, with `V` = 0.8368. On Level 1 it moves `κθ` by 1.7617 against −15 for the prompt loop, with `V` = 0.9341. The seam readings of S's field change at every step, and the calendar loop reads them at later records. With a field step between the exchanges the phase is the charge times the sum of the seam owners' running-sum potentials at the records of the crossings, plus a part that the exchanges of P give among themselves. The receipt holds both routes as equal rationals.

## Controls

| Control | Outcome |
| --- | --- |
| K1. Zero charge | The upper weak single reads the null in all 18 lines. |
| K2. A planted gradient on the seam potentials | The loop phase is unchanged as a rational at every setting. On a route that does not close the same gradient changes the number (test file), so the control can fail. |
| K3. The registered lift: the same programs with the registered operations and the face step at unit weight, through the code of the premise test | One value at the three settings in every design. The lower weak single in D2 calendar and D3 equals the stored readings of [`interference.json`](../../premises/seam_field_on_matter/interference.json). No registered operation carries the dependence. |
| K4. `κ = 36` | Every phase is half of its value at `κ = 18`, and `V` rises (0.8986 on the cell, 0.8712 on Level 1, D2 prompt). The coefficient is the declared action unit. |
| K5. Planted wrong forms against the brute force | The setting-dependent phase with reversed sign misses by 0.297, and `κ` doubled by 0.070. The brute force resolves the form. |
| K6. A reader that translates the seam and face registers by the difference of the two words | Blind on this construction, as derived before the run: its amplitude has modulus 1 and one phase at the three settings in all three designs (departures 0 at ten decimals). |

## What the result decides

1. **The premise.** On the declared construction the phase of a carried charge is its charge times the flux that the enclosed face reads, over `κ`, and the phase of a delayed crossing is the action difference that the Lean theorem states. Link 4 of the row 31 chain and link 5 of the row 05 chain hold for a charge carried by booked exchanges on that construction, conditional on c2 to c5 and T1 to T3. The sheets list this run as outstanding.
2. **The reader.** The sheets name the joint reader as the deciding record. On this construction the translation that the joint reader applies is the displacement operator of the loop, so it cancels the phase (K6). The matter reader carries the reading, with a visibility of 0.76 to 0.81 for one unit of e.
3. **Where the reading comes from.** The dependence follows from c4 and T1: the exchange shifts a seam reading, the flux of a face is conjugate to the circulation of the seam readings by the declared bracket, and `1/κ` is the declared unit (K4). Under the registered operations with the unit-weight lift the same reader reads one value (K3). The reading is a declared one, which the bar marks 🚧.
4. **The grades.** No clause of either test is read. Row 31 has no discrete level of a charge bound to, or carried around, a source: the one discrete set on record is the spectrum of the registered cell generator and is the same at every flux, and the loop phase is a continuous number read at three settings. Row 05 has no static dipole (proved zero on source-free waits), no pair of rates and no precession of a resting two-valued record.

**The strongest argument for Partial on row 31.** Orbital quantization is the statement that the phase of a charge around a closed route is single-valued, and a flux shifts the allowed values. The quantity in that statement is read here on the registered exchange operations, it depends on the flux and on the charge (A1, A3, K1), and the audit holds rows 12 and 30 at Partial on a declared table and on a supplied array. **Against it.** The row's observable is a set of levels, and none is read: the phase is a premise of link 4, links 5 and 6 are open, and nothing is bound. Row 03 is Open with the strict-pair beat of the same declared `κ` on record, and row 14 is Open where a supplied placement is read through a declared table. The pre-registration wrote before the run that a pass alone carries no Partial. If an audit reads the loop phase as a part of the row's observable, the part is on record here with its declared pieces, and the mark stays 🚧.

**The strongest argument for Partial on row 05.** The flux-dependent phase of a carried charge is the orbital half of the comparison g = 2ω_s/ω_c. **Against it.** It is one phase at one record of a changing field, read on a carried stock and on no stationary state; the dipole clause has an adverse theorem; the spin half has no record.

## What is declared or supplied

- c2 to c5 of the specification, with `κ = 18`, and T1 to T3 of this test. T1 stands in no sentence of the specification: it extends the write rule of the electric seams ("The flux shift acts in the same term as the matter write with its original amplitude") to the quantized field as the pair-field instrument does for a strict birth.
- The incident word of S: a base word, the herald word, and the circulation word, installed as a sharp word. On source-free waits the field of S changes at every step, and the flux is read at the one record at which P starts.
- The control bit of P and its controlled bookings (commissioned), the booking of the route, the neutral upper singles on the Level 1 route, and the unit weight of the cell chart.
- The closed form and the brute force share the statement of c4. Their agreement checks the algebra on a carried charge and fixes no independent coupling.

## Not addressed

A charge that the law moves, its inertia and any bound level (links 5 to 7 of row 31). A range with three directions. A static flux: none exists on source-free waits, so no rate of a loop phase per record was read. The lines of a charged load on one cell under a continuous exchange with the quantized field: on the declared construction every exchange displaces a seam, and that coupled problem was not computed. A two-valued record at fixed charge, the rates ω_s and ω_c and the dipole at a distance (links 6 to 9 of row 05). Levels 2 to 4 and Level 202. Finite count banks: every reading is an exact probability.

## Additions after the pre-registration

The second hand-made chart (a tetrahedron with one gateway abstained, areas 1/2, 1/2 and 1, whose two modes are not degenerate): largest deviation 3.1 × 10⁻¹⁵, planted forms miss by 0.407 and 0.114, joint reader blind. Three tests: a wrong vacuum covariance misses the brute force, the gradient moves an open route, and the Collider's own chart and vacuum code, which rebuilds Level 1 from the registered seed, returns the same visibilities and stability number (skipped without the checkout beside this repository or without Node). The sign convention of criterion A2 was corrected inside the pre-registration before any reading. The receipt gained a `summary` block of numbers that follow from the readings; the second run that wrote it returns every reading of the first run unchanged. No criterion was changed after a reading.

## Replay

From the repository root. The script takes about one minute. `--verify` recomputes everything, compares with the receipt and writes nothing.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B model/candidate_laws/reciprocal_seam/openwave/row_31/loop_phase/loop_phase.py --verify
OPENBLAS_NUM_THREADS=1 python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_31/loop_phase/test_loop_phase.py
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_05.stationary_source
```

The receipt records the SHA-256 of the specification, the registered electric code, the run manifest, the Level 1 archive, the premise-test code and receipts that it reads, and the pre-registration.
