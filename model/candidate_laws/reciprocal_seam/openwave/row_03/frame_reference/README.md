# Do the registered feedback processes leave a count reading of a cell's gaps?

Link 10 of the [solution of row 03](../../solutions/row_03.md) is the first open link of its chain: an energy reading of the gap whose beat the owner's clock records, independent of that clock, with one constant for every line ([register](../../../../../../docs/registers/OBSERVABLES.json) entry PR-157, clause "phase rate equal to energy"). [Resonance on one cell](../../experiments/cell_resonance/README.md) names the record that would supply it: the populations of the four port-zero frames of the cell in a reference that a registered process of the law leaves, with (log population ratio) / (click line) one positive constant on three independent gaps (Lean [`slope_eq_beta`](../../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean#L296), with the Gibbs form and β as declared clauses). The [audit of 10 December](../../AUDIT_20261210.md) names that reading as the smallest step for the row. This test takes it. [Clause audit of the row](../CLAUSE_AUDIT.md)

**Outcome: no registered process leaves the count observer a reading of the gaps with one constant.** Six registered processes were examined. None of them writes to the hand of a cell on a record of that hand, and none of the 259 populations judged on them meets the criterion. A composition that this test declares from registered operations, a port-zero read that selects the number of booked pulses, does leave non-uniform references with four occupied frames. On all twelve such programs the log ratios fail the criterion, the closest by 69 percent against a tolerance of 1 percent. All four controls pass, and the criteria were fixed in [`prereg.json`](prereg.json) before any population was computed.

## The question

Does a feedback process that the [specification](../../../SPEC.md) registers, one that reads a record and writes conditionally, leave a non-uniform stationary or post-process population on the port positions of one load in one twelve-port cell? These are the degrees of freedom whose level differences are the owner's click lines. If it does, do the log ratios of the four frame populations read the level differences with one positive constant on three independent gaps? A yes gives observers an energy reading of the gaps from counts alone, ln(p_k / p_l) = β (E_l − E_k), independent of the owner's clock: the content of link 10. A uniform reference, or a non-uniform one that no single constant fits, leaves link 10 without that record.

## Observers and readings

- **O, the cell owner.** Clock: its own hand, the booked exposure in pulses of π/6 (items 4 and 5 of the specification). O reads the sharp port-zero click and runs each process word as an ordered sequence of completed receipts: a read, an instruction, a booked pulse. A word has an order and a booked dwell of O. No global time enters.
- **W, the count observer.** W reads the population of each of the four port-zero frames as the exact probability of the outcome "frame k" of a four-outcome detector on the reference that the word leaves. W books no exposure and takes no clock input. The frames are the normalized components of the port-zero load in the four levels of the registered one-cell generator `chamber(CELL_SEAMS)` ([`tag_phase.py`](../../row_02/energy_exchange/tag_phase.py), [`carrier.py`](../../../../../executable_model/carrier.py), κ from [`replay.py`](../../../../../experiments/joined_seam/replay.py)). Their weights in the port-zero load are 1/12, 1/4, 5/12, 1/4, and their levels above the common contrast energy 40 are 0, (5 − √5)/2, 3, (5 + √5)/2. This is reader (c) of the resonance test.
- **Comparison.** β_kl = ln(p_k / p_l) / (E_l − E_k). The lines are the exact level differences, which are O's six click lines (O's fitted lines lie within 8e-15 of them in the resonance test). The three independent gaps are the registered clock line (5 − √5)/2 = 1.381966, then 1.618034 and 0.618034.
- **Preparations.** A: one load at port zero. B and C: the fresh cosine and sine clock preparations of item 5. D: one load at a uniformly drawn port, the native unital preparation of the resonance test.

Every reading is an exact probability. No counts are drawn and no seed enters.

## Registered feedback processes and where each acts

| | Process and source | Reads | Writes conditionally | Acts on | On the hand of a cell |
| --- | --- | --- | --- | --- | --- |
| F1 | Renewal of an observer record ([specification](../../../SPEC.md), [`engine.py`](../../../engine.py)) | The home catalogue and the neighbours' catalogues at the previous version | Appends each novel origin and seals at the first empty comparison | The classical origin catalogue of each owner | Nothing by the law: the exposure of the journal readout is unspecified ([clock record](../../../CLOCKS.md)). The three supplied hand programs of [`clocks/audit.py`](../../../clocks/audit.py) book 0 pulses, 1 pulse per commit or 1 pulse per new remote reading. |
| F2 | Primary repair with its strict write and quiet branch (item 2; `Run::process` of [`coupled_run.cpp`](../../../coupled/coupled_run.cpp)) | Mutual enrollment and the coarse guard "absolute contrast is two" on the sharp home loads of two owners | Strict: (2, 0) or (0, 2) to (1, 1) with collar and flux. Quiet: restores the staged stock. Abstention: no material measurement | Sharp home loads, the weak stocks of a formed pair, the collar of the work seam, the seam flux | An owner with one load meets contrast 1, 0 or −1 for peer loads 0, 1, 2: quiet for every peer. |
| F3 | Booked terminal measurement (item 3; `Run::probe`, `terminal_grant`, `acquire`) | Enrollment bits, ballots, formed status, custody | A grant or a refusal code; on a grant the chart, trial and analyzer, the return over the same gateway and the pointers | The five-level code of the admitted stock, its gateway and held reference | Books the exposure 12 · length(chart) + ticks(trial) + 12 pulses, a function of records that do not depend on the hand. The kernel states: "No detector reads feed into another source's grant or pointer." |
| F4 | Clock service (item 5; hand block of `Run::probe`) | The sharp port-zero click of a fresh cosine or sine preparation after the booked exposure | Nothing: the click is stored and no instruction uses it | The two port-zero modes of the hand, on a matched held preparation | Booked exposure, then a sharp read without feedback. |
| F5 | Electric seam write and face step (section "Electric seams") | No read of its own: the flux shift rides in the strict write of F2, and the face step is reversible | As F2 | Seam flux and face values | Nothing. |
| F6 | Reader apparatus of a strict pair and its continuing record program (declared construction c1 and c6; [clock record](../../../CLOCKS.md)) | The X read of the pair reader | X = +1 selects HOLD, X = −1 selects one further ADVANCE; pointer copy and reset | The two-state code of a strict pair, its program memory and record register, with the fixed faithful reference (3/4) P + (1/4)(I − P) | Nothing. Its reference is fixed by declaration: a supplied reference for the pair, and no population that a process leaves. |

F1, F2, F3 and F6 read a record and write conditionally. F1, F2 and F3 condition on records that the hand does not influence (catalogues, home loads, enrollment, ballots), and on the hand they book an exposure or nothing. F4 reads the hand and feeds no instruction. No registered process writes to the hand on a record of the hand.

## Words and pre-registered criteria

**Tier 1, the registered processes as registered.**

- *T1a, primary repair.* F2 on every enrolled gateway of a one-load owner against peer loads 0, 1, 2, and on the 30 internal seams for the 12 one-load words. Judged: the post-process population from A, B, C, D.
- *T1b, journal with a hand program.* F1 with 0, 1, 3, 12, 79 or 182 unread pulses (the first repair of observer 5, its whole journal with seal, its terminal exposure). Judged: the post-process population from A, B, C, D.
- *T1c, booked clock service.* F3 and F4: a booked exposure of n pulses, then the sharp port-zero read that no instruction uses, for each of the 33 outbound exposures of release `20261201-versioned-v3` ([`clocks/results.json`](../../../clocks/results.json)). Judged: the population after one pass from A, B, C, D, and the stationary population of the repeated word from A, B, C.

**Tier 2, a composition declared by this test.** One round is the sharp port-zero read of F4; after a click O books a pulses, after no click b pulses (a park for 0), for all 16 pairs (a, b) with a, b in {0, 1, 2, 3}. The read, the park and the pulse are registered operations, and the instruction rule is that of F6. The released kernel runs no instruction that depends on the click, so the composition on the hand is a declaration of this test. No eigenvector, level or population enters a program. Programs with a = b are the unread service. Judged: the stationary population (Cesàro limit of the repeated round) from A, B, C. Tier 2 is the least composition of registered operations that feeds a read of the hand back to the hand, the kind of process that the solution names as the source a reference needs.

**Criteria**, from [`prereg.json`](prereg.json):

- **N, no reference.** All six |ln(p_k / p_l)| are at most 1e-40 (80-digit arithmetic).
- **P, one positive constant.** Every frame is occupied, β fixed on the clock line is positive, and each of the two held-out gaps, 1.618034 and 0.618034, gives a β within 1 percent of it.
- **X, a reference without one constant.** Any other case: an empty frame, a fixed β that is zero or negative, or a held-out gap that deviates by more than 1 percent.
- **Verdict rules.** A positive for link 10 is a tier 1 word of class P with control 4 passed. Class P on tier 2 alone would be a result on a declared composition and no record of the registered processes. Class X on a stationary population with four occupied frames counts against the energy reading for that word: W then holds a count reading of the gaps, and it is not one constant times O's lines. Class N on every tier 1 word leaves the energy reading without a record. A population declared as e^(−βH), a bath with declared levels and a process that takes an eigenvector or the spectrum as input are supplied references and appear as controls only.
- **Tolerance.** Every population is an exact probability, so a reference of Gibbs form agrees to the numerical zero. One percent is the scale of the line comparison of the resonance test and admits a reference that is Gibbs up to corrections of that size.

## Result

| Word | Populations judged | N | P | X | What W reads |
| --- | ---: | ---: | ---: | ---: | --- |
| T1a, primary repair on a one-load owner | 4 | 1 | 0 | 3 | The guard is false for peer loads 0, 1, 2 and on all 360 evaluations of the 30 internal seams on the 12 one-load words (60 at contrast one, none at contrast two). The repair is the quiet branch in every state of the hand, and W reads the preparation: −0.795, −0.316, +0.827 on the three gaps from A, two empty frames from B and C, the uniform population from D. |
| T1b, journal with a hand program | 24 | 6 | 0 | 18 | No frame population changes (largest change 1.0e-79). |
| T1c, booked service, one pass at each of 33 exposures | 132 | 33 | 0 | 99 | D stays uniform. From A, B and C a held-out gap deviates from the fixed constant by 100 to 2,281 percent. |
| T1c, booked service, repeated | 99 | 81 | 0 | 18 | At 27 exposures the stationary population is unique and uniform (largest \|ln ratio\| 2.3e-77). At the six exposures that four divides (24, 60, 72, 84, 96, 108) it depends on the preparation: 1/18, 1/3, 5/18, 1/3 from A and 41/108, 7/36, 25/108, 7/36 from B and C, with held-out deviations of 109 and 122 percent. |
| T2, feedback programs, a ≠ b (12 programs) | 36 | 0 | 0 | 36 | Four occupied frames in every case. Closest to one constant: program (1, 0) from B, with a held-out deviation of 69 percent. |
| T2, programs with a = b (4 programs) | 12 | 9 | 0 | 3 | (1, 1), (2, 2), (3, 3): uniform. (0, 0) is one read and leaves the preparation after one unread read. |

Tier 1 holds 259 judged populations: 121 of class N, 138 of class X, none of class P.

**The six exposures that four divides.** At these exposures the line at 3 turns a whole number of times (3 · 4 · π/6 = 2π), so the levels 0 and 3 share one phase of the pulse word, and the combination of their two frames that is dark at port zero is kept by every round. The other three directions share the remaining population equally. That closed form gives the fractions of the table, and the test file checks them. The pre-registration stated the inference that every unread word leaves the uniform population; the run contradicts it at these six exposures. The service is unital there too, and its stationary population is the part of the preparation that the dark combination holds. No constant fits it.

**The twelve feedback programs**, stationary populations and β on the three independent gaps:

| (a, b) | Stationary population | p_0, p_1, p_2, p_3 | β at 1.382 (fixed) | β at 1.618 | β at 0.618 |
| --- | --- | --- | ---: | ---: | ---: |
| (0, 1), (0, 2), (0, 3) | unique: the port-zero load | 0.0833, 0.2500, 0.4167, 0.2500 | −0.795 | −0.316 | +0.827 |
| (1, 0) | depends on the preparation; from A | 0.3778, 0.2876, 0.0987, 0.2359 | +0.197 | +0.661 | −1.410 |
| (1, 2) | unique | 0.2505, 0.2311, 0.2829, 0.2356 | +0.058 | −0.125 | +0.296 |
| (1, 3) | unique | 0.5101, 0.1256, 0.1690, 0.1954 | +1.014 | −0.184 | −0.235 |
| (2, 0) | depends on the preparation; from A | 0.2556, 0.4035, 0.1453, 0.1956 | −0.330 | +0.631 | −0.481 |
| (2, 1) | unique | 0.2137, 0.2691, 0.2432, 0.2740 | −0.167 | +0.063 | −0.193 |
| (2, 3) | unique | 0.5112, 0.1363, 0.1471, 0.2054 | +0.957 | −0.047 | −0.540 |
| (3, 0) | depends on the preparation; from A | 0.0828, 0.5540, 0.2159, 0.1473 | −1.376 | +0.583 | +0.618 |
| (3, 1) | unique | 0.1147, 0.2750, 0.2787, 0.3316 | −0.632 | −0.008 | −0.281 |
| (3, 2) | unique | 0.1345, 0.2837, 0.2905, 0.2913 | −0.540 | −0.015 | −0.004 |

- A program with a = 0 stops at the port-zero load: after a click O parks, and the next read clicks again. Its frame populations are the frame weights, the reading −0.795 to +0.827 that the resonance test took on the port-zero load.
- A program with b = 0 parks after no click and keeps every state that is dark at port zero (stationary space of dimension 9). Its population depends on the preparation. From B the program (1, 0) reads +0.305, +0.329, +0.095, the closest of all 36 readings to one constant.
- Program (1, 3) reads +1.014 on the clock line and a negative β on both held-out gaps. A reading taken on the clock line alone would report a positive constant; the two held-out gaps reject it.
- The nine programs with a unique stationary population give the same population from A, B and C.

The populations of the feedback programs are set by the frame weights and by the phases of the booked pulses. The levels do not order them with one constant.

## Controls

1. **Native unital preparation.** D read directly gives 1/12 on each frame and log ratio 0 on all six lines. After the 39 tier 1 words applied to D the largest |ln ratio| is 1.9e-79. Passes; it fails if any ratio exceeds 1e-40.
2. **Planted Gibbs reference at β = 1/2.** The reader returns 1/2 on all six lines (largest distance 2.3e-80), class P. This is a supplied reference; it shows that the reader resolves a constant.
3. **Planted non-Gibbs populations.** With p_k proportional to exp(−(E_k/2)(1 + 0.02 E_k)), the curvature of the planted battery of the resonance test, the reader returns 0.5138 on the clock line and 0.5438 and 0.5662 on the held-out gaps, 5.8 and 10.2 percent away: class X. The frame weights 1/12, 1/4, 5/12, 1/4 return −0.795, −0.536, −0.304, −0.316, 0, +0.827, the six values of the resonance test: class X. The unit tests place the boundary: a held-out deviation of 0.9 percent passes and one of 1.1 percent fails.
4. **Changed cell, ports 1 and 2 disconnected.** The condition of this control is a main reading of class P, and no main reading is of class P. It ran as a check of the reader on changed levels. The changed cell has five port-zero frames with weights 1/10, 1/5, 1/10, 2/5, 1/5 and levels 0, 2 − √5/2, 2, 5/2, 2 + √5/2 above the common energy 32. The planted Gibbs reference of the changed generator reads 1/2 on all ten pairs of frames. The stopping program (0, 1) reads the changed frame weights 0.1, 0.2, 0.1, 0.4, 0.2, so the reading moves with the cell. All twelve feedback programs are of class X on the changed cell (smallest held-out deviation 219 percent).

**Second method.** Float64 on every connected port, with pulse words and frames from a numerical eigendecomposition and the repeated rounds applied in blocks. It shares no reduction with the first method. The largest difference of a judged population is 6.1e-11, at the repeated service of 97 pulses, against a criterion of 1e-9. The place of that largest difference follows the rounding of the platform, so the receipt comparison reads its size and leaves the place aside. The first form of this method missed the criterion at that word (1.53e-9): it took the 97th matrix power of a float64 pulse, whose rounding (unitarity defect 3.2e-13) the slow decay of that word amplifies (second eigenvalue modulus 0.99967). The pre-registered description names that first form. The pulse words were moved to an eigendecomposition. The criterion, the first method and every class are unchanged, and the receipt records the revision.

**Checks of the first method.** The span of e_0, H e_0, H² e_0, H³ e_0 is invariant exactly (SymPy), and to 1.7e-79 in the 80-digit basis. The pulse agrees with its spectral form to 8.4e-80. The fresh preparations reproduce the registered click law 1/6 + cos(Δt)/(4√3) and 1/6 + sin(Δt)/(4√3) at the 33 exposures to 2.0e-15.

## What the result decides

**For link 10.** The record that the solution and the audit name, the frame-population reader on a reference left by a registered feedback process, comes out without one constant. On the registered processes as registered, no feedback reaches the hand: W reads the population of the preparation, the uniform population, or at six exposures a part of the preparation that a dark combination holds. On the declared composition that does feed the click back to the hand, W holds a count reading of the gaps on twelve programs, and on every one it is not one constant times O's lines. Link 10 stays the first open link of the chain. The energy reading of the cell's gaps from counts is supplied neither by the registered processes nor by the declared composition.

**What a positive reading would need.** A reference of Gibbs form has frame populations in the ratios e^(−β ΔE) for every pair of levels. No registered operation of the hand holds those numbers: the read holds the frame weights, and the pulse holds phases. A process that brings them in, a bath with declared levels or a program selected from the spectrum, is a supplied reference under the rules of this test. The other route that the solution names is a recoil on a mass shell.

**For the row.** The beat that an observer reads along its own clock (links 4 to 6) is untouched. This test moves no grade; an independent audit decides the standing of the row.

**For row 02.** The same record was named as the work standard of a vacuum-referenced weighing. This route does not supply it.

## What weakens the result

- **Tier 2 is a declared composition.** The released kernel runs no instruction that depends on the click. The family is finite: 16 memoryless programs with at most three pulses per instruction. A program with memory or longer pulse words can leave other populations. A program selected to reach e^(−βH) takes the spectrum as input and would be a supplied reference.
- **The hand of the kernel is a matched held preparation.** The reading of F2 on the hand treats the owner of the hand as a one-load owner, on which the kernel's guard is false. The strict branch needs a double beside a vacancy, which lies outside the one-load words; the levels of load words are other degrees of freedom, and the [native two-station load records](../../row_02/NATIVE_ENTROPY_REFERENCE.md) of row 02 fit no contrast temperature on them.
- **W's detector settings come from the generator.** The frames are eigen-frames of the registered generator. W's counts are independent of O's clock; the settings of its detector are not independent of the generator.
- **Order of the pre-registration.** That `prereg.json` preceded every population rests on the note in that file; no time-stamped log confirms it. The file states the inferences made before the run, and the run contradicted one of them.
- **Control 4 ran in its unconditional form only.** With no main reading of class P, the test that a positive reading moves with the changed levels had nothing to act on.
- **Exact probabilities.** No counts were drawn. A counted version needs a counting allowance beside the 1 percent.
- **Second method revised after the first run**, as stated under the controls.

## Not addressed

The rungs of the commissioned battery of the resonance test. The recoil route. Words of two or more loads, and federations of cells. Disconnections other than ports 1 and 2. The reference of F6 on a strict pair, beyond its classification as supplied. Of release `20261201-versioned-v3` the test reads the 33 booked exposures and the journal counts of observer 5 from `clocks/results.json`; no run file of release `20261203-electric-seams-v1` is read, since the cell is exact. The test adds no Lean file.

## Reproduce

From the RER root, with a Python 3 that has NumPy, SciPy, SymPy, mpmath and pytest. Each command takes about a minute, single-threaded.

```sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_03/frame_reference/frame_reference.py
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_03/frame_reference/frame_reference.py --verify
python3 -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_03/frame_reference
```

The first command rewrites [`frame-reference.json`](frame-reference.json), the receipt with every number above. The second recomputes, compares with the receipt and writes nothing. The third runs [`test_frame_reference.py`](test_frame_reference.py): the recomputation against the receipt, the four controls, the classes of both tiers and three closed forms (the six exposures that four divides, the stopping programs, the programs that park after no click). The code is [`frame_reference.py`](frame_reference.py).

| Input | SHA-256 |
| --- | --- |
| [`prereg.json`](prereg.json) | `271dbd2dbe6adb84a00c3a08d85a1829cb7c9e11757278e8e1f3325c715d2749` |
| [`SPEC.md`](../../../SPEC.md) | `2ad70fc0230d88d299fde295ea3cdc0b0e8025b3179d5d76ab1ac978c8ab0551` |
| [`CLOCKS.md`](../../../CLOCKS.md) | `756349eb0479da0a64df4abc6a228ec37ad2fdc8fb49a42962047e3add9f7f45` |
| [`coupled/coupled_run.cpp`](../../../coupled/coupled_run.cpp) | `18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1` |
| [`clocks/audit.py`](../../../clocks/audit.py) | `b8a579d5aa700ad7c7639fb02c45898bdef16b7713953f7488fe3752258bdfc4` |
| [`clocks/results.json`](../../../clocks/results.json), release `20261201-versioned-v3` | `dfe422b19d7584295da5d702a5efe0cbe1c1aadc467ef5222c4751c16f75af33` |
| [`row_02/energy_exchange/tag_phase.py`](../../row_02/energy_exchange/tag_phase.py) | `89b5e6b62b910e416339b78f8205fe696299017194cc5cd99f42adda83fbde46` |
| [`model/executable_model/carrier.py`](../../../../../executable_model/carrier.py) | `327fc33189ff6242f7367f625a3f70d97167e79bd4f8a740266d7eb09e237bbd` |
| [`model/experiments/joined_seam/replay.py`](../../../../../experiments/joined_seam/replay.py) | `d777cf61d5647650e452575ffcd6a68ab5aa636987ebf69145db801bc0566806` |
