# Full-turn sign of the charged single on the registered one-cell code

Rows 07 and 06 of the OpenWave table, on the Reciprocal Seam law. The record proposes **Open** for row 07 and **Open** for row 06. The expected OpenWave mark is under construction for both rows.

A sign of −1 after one full turn, with a return after two, exists on one preparation: the charged lower single under two half-turn rechartings about the one two-fold axis that keeps its charge. A controller books that word. The sign follows the word and does not follow the turn. Five registered vertex turns about any port axis are also one full turn, and there the charged single reads +1 while a planted spin-half record reads −1 on the same meter.

[Pre-registration](prereg.json) · [Script](turn_sign.py) · [Receipt](turn-sign.json) · [Tests](test_turn_sign.py)

## Question

The row 07 test reads: "a measured sign of −1 under a 2π rotation or under the exchange of two cores; a half turn that the dynamics selects against a polar control earns partial". The row 06 test reads: "field-carried J = ℏ/2 on the electron state". By the maintainers' answer on issue 783 the words "field-carried" name a mechanism that is not required, and the reading is J = ℏ/2 on the electron state.

As readings of named observers the clauses are:

1. **Full-turn sign.** A receiver R holds one charged single in a turned arm and a parked copy. After one full turn of R's sky directions the path meter reads dark (overlap c = −1). After two turns it reads bright (c = +1). A polar control reads bright after one turn.
2. **Exchange sign.** Two independently prepared charged singles are exchanged through a junction. The path meter against the unexchanged arm reads c = −1.
3. **Half turn, for partial credit.** A native process returns a record under a half turn where a polar control does not return.
4. **Row 06.** The generator of R's sky turn reads +1/2 and −1/2 on the two-level record of the charged single at fixed charge −e, in the unit in which a direction record reads +1, 0, −1.

This test decides two things on the registered five-level code of one twelve-port cell. Does the charged lower single read −1 after one full turn and +1 after two, with a polar control at +1? Is that sign the same for every way the registered operations compose one full turn, or does the lift that a word declares fix it?

## Observers and readings

**R** holds one sharp stock at one port of its cell and a parked copy as phase reference. R reads a path meter: bright with probability (1 + Re c)/2, where c is the overlap of the turned arm with the parked arm. R reads the code charge of the turned arm with the registered table. Every reading is a probability on R's records. A word has an order of booked steps on R's own record sequence and no duration.

**The controller** books a word of exposures or vertex turns on the code of the stock in the turned arm. Every turn of this test is such a booking. No completed primary service of the law turns a code. The [certificate of the words](../../../coupled/gauge/atomic-rechart.json) states that their realization as a source-owned actuator is a separate premise.

**The cut owners** on R's closed cut read the prepared seam values. No operation of this test moves a stock or writes a seam, and their reading is not computed here.

The code is that of [`coupled/make_tables.py`](../../../coupled/make_tables.py): projectors P_p on the three colour levels and Q_p on the two weak levels, generator H_p = P_p − Q_p ([SPEC](../../../SPEC.md), material repair, item 4), pulse(p, t) = exp(i t H_p), and the registered vertex turn rot[p] = pulse(opp(p), −72°) pulse(p, 72°). The charged single is the weak lower level, charge −e. The weak upper level has charge 0. All amplitudes are exact in the field of twentieth roots of unity. No release data is read.

| Reading | What R reads |
|---|---|
| T1 | The lower single under R_p(j) = pulse(opp(p), −j·36°) pulse(p, j·36°), j = 0 to 20, at each of 12 ports. Member j = 2 is the registered vertex turn. The colour block of R_p(j) is the rotation by j·36° about the port axis, so j = 10 is one full turn of R's sky directions |
| T2 | The n-th power of both certificate lifts of every port map of order n |
| T3 | One exposure of one registered generator through 360° |
| T4 | The certificate word of the identity map, [2,2,6,2,2,6] |
| F | The code charge of the lower single after each of the 30 half-turn lifts, and every level on the lifts that keep the charge |
| D | The exponential of the registered port sum, and the charge-keeping half-turn multiplied by it |
| E | The half sky turn R_p(5) on the weak pair, the polar control and the planted record |
| J | The generator H_p − H_opp(p) of the family R_p on the weak pair and on the colour triple |
| P | The planted record of K1 carried along the same certificate words. Added after the first run of T1 to J. No criterion reads it |

## Criteria

[`prereg.json`](prereg.json) was written before any reading of T1 to J was computed. The script holds its SHA-256, `997eb775e687541c56a795d8f8fd30aa6c0a317f30e893d413af767f5b3a36b3`, and a test compares it. No time-stamped log confirms the order.

| Criterion | Passes if |
|---|---|
| a1, the reading exists | One registered word with the identity port map reads c = −1 on the lower single after one application and +1 after two, with charge −e at probability 1 after every half-turn, while the double and the polar control read +1 |
| a2, the sign belongs to the turn | Every realization of one full turn reads −1 on the lower single: T1 at 12 ports, T2 on 118 lifts, T3 at 12 ports |
| a3, the sign survives a covariant relift | The half-turn of D reads −1 after two half-turns |
| a4, the sign is on the load-one levels | The word of a1 reads −1 on all five load-one levels. It fails if the sign is −1 on the two weak levels and +1 on the three colour levels |
| b, the half turn | Classification of E: ABSENT, DECLARED IDENTITY or STATE-DEPENDENT |
| c06, the half unit | The generator of J reads ±1/2 on the weak pair and the weak block of the vertex turn has trace ±(1 + √5)/2 |

Decision rule. Clause (a) is an outcome of the process only if a1, a2, a3 and a4 all pass. It is declared by the lift if a1 passes and a2 or a3 fails. The record proposes Partial for row 07 only if clause (a) is an outcome of the process or a native reading on file supports the classification of (b). The record proposes Partial for row 06 only if c06 passes on a record at fixed charge −e.

### Limits of the pre-registered criteria

The run exposed four defects of the pre-registered text. The text stands as written and the verdicts below follow it.

1. **a1 and a4 exclude each other.** a1 takes the colour levels as polar control, which have to read +1. a4 asks for −1 on the same levels. No reading passes both, so the verdict "outcome of the process" was out of reach. With the six-ring record on file before the run, the rule could return only Open for row 07. The run decides the reason and could not move the grade upward. A [test](test_turn_sign.py) documents this.
2. **The T2 part of a2 is passed by no two-valued record.** For a port map of odd order the two lifts differ by −1, so their n-th powers have opposite signs. The planted spin-half record reads −1 on 56 of the same 118 words and +1 on 62. The failure of a2 on T2 alone carries no weight. T1 and T3 carry a2, and each is paired with the planted record on the same meter.
3. **Class ABSENT of criterion b cannot occur.** A turn of a two-level record returns at least its two axis states.
4. **The rule names no verdict for a1, a2, a3 passing with a4 failing.** The script labels that case. It did not occur.

Reading P answers defect 2. It uses the planted record of K1 as R's independent record of the turn: along a word with the identity port map the planted record reads −1 for an odd number of full sky turns and +1 for an even number. P was added after T1 to J had been read and has no pre-registered criterion.

## Result

| Reading | Value | Criterion |
|---|---|---|
| T1, lower single after one full sky turn | +1 at 12 of 12 ports, −1 at 0 | a2 fails |
| T1, c at half, one, three-halves and two turns | −1, +1, −1, +1 at every port. Re c = cos(j·36°) at every j, the series of the polar control | |
| T1, bright series at port 2, j = 0 to 5 | Lower single and polar control: 1, 5/8 + √5/8, 3/8 + √5/8, 5/8 − √5/8, 3/8 − √5/8, 0. Planted record at j = 5, 10, 20: 1/2, 0, 1 | |
| T1, five registered vertex turns | The identity on the five levels at 12 of 12 ports | |
| T1, code charge between the steps at port 2 | −e with probability 3/8 + √5/8 or 3/8 − √5/8 at the steps between j = 0, 5, 10. After one vertex turn it is 3/8 − √5/8 | |
| T2, 118 lifts of 59 port maps | 74 read −1, 44 read +1. Order 2 (15 maps): both words −1. Order 3 (20 maps) and order 5 (24 maps): one word of each sign on every map | a2 fails, without weight |
| T2, shortest-word convention of `make_tables.py` | −1 on 8 of 20 maps of order 3 and on 14 of 24 maps of order 5 | |
| T3, one generator through 360° | The identity on the five levels at 12 of 12 ports. Lower single +1 | a2 fails |
| T4, word [2,2,6,2,2,6] | Colour levels 1, 1, 1. Upper −1. Lower −1. Double 1 | |
| F, 30 half-turn lifts | The lower single reads −e after one half-turn with probability 1/4 on 8 lifts, 3/8 − √5/8 on 8, 3/8 + √5/8 on 8, 0 on 4 and 1 on 2 | |
| F, the charge-keeping map | One map, [11,2,1,8,7,10,9,4,3,6,5,0], words [6,2,2,2,6,6,6] and [6,2,2,2,2,6,6,2] | |
| F, amplitudes after 1, 2, 3, 4 half-turns | Lower −i, −1, i, 1 on the first word and i, −1, −i, 1 on the second. Upper i, −1, −i, 1 and −i, −1, i, 1. Double 1, 1, 1, 1. Colour 1 and 2: −1, 1, −1, 1. Colour 3: 1, 1, 1, 1. Charge −e with probability 1 after every half-turn | a1 passes |
| F, bright after one and two full turns | Lower 0, 1. Upper 0, 1. Double and colour levels 1, 1 | a4 fails |
| F, charge inside one half-turn word | After each of the seven vertex turns of the first word: 3/4, 1/2, 1/4, 5/8 + √5/8, 5/8 + √5/8, 3/4, 1 | |
| D, port sum | Diagonal 4, 4, 4, −6, −6. Its exposure at 90° is (colour 1, weak −1) and equals the word of T4. At 45° it is (colour −1, weak i) | |
| D, relifted half-turn | Same port map on all twelve generators, determinant 1 on the five-level code and −1 on each block. Lower single after one and two half-turns: 1, 1 on the first word and −1, 1 on the second | a3 fails |
| E, half sky turn | Weak block −I at 12 of 12 ports, +I at 0. Polar control −1 at 12. The planted record is returned in every state at 0 ports | b: DECLARED IDENTITY |
| J, generator of the registered turn | +1 and −1 on the weak pair at 12 of 12 ports, ±1/2 at 0. +1, 0, −1 on the colour triple at 12. Trace of the weak block of the vertex turn: −1/2 + √5/2. A turn of 72° on a record of magnitude 1/2 has trace 1/2 + √5/2 | c06 fails |
| P, planted against lower single on 118 words | Both −1 on 46. Planted −1 and lower +1 on 10. Planted +1 and lower −1 on 28. Both +1 on 34. The signs differ on 38 words | |
| P, the rule | On 120 of 120 words the lower sign is the planted sign times −1 to the number of vertex turns | |
| P, charge-keeping words | 14 and 16 vertex turns per full turn. Planted −1 then +1. Lower −1 then +1 | |
| P, five and ten vertex turns about one port | Five: planted −1 at 12 ports, lower +1 at 12. Ten: both +1 at 12 | |

Verdicts of the pre-registered rule: clause (a) **declared by the lift**, clause (b) **declared identity**, c06 **fails**.

### Records on file that the assessment reads

| Record | Reading |
|---|---|
| [Junction exchange of two lower singles](../exchange-routes.json), field held | Changed seam and face readings 0 and 0. Sharp overlap 1. Bright and dark counts 8192 and 0. With a calibrated path minus: 0 and 8192. With a retained origin marker: 4024 and 4168 |
| [Booked exchange terms](../../premises/spin_and_exchange/exchange.json) | 245 terms checked, amplitudes −1/2, 1/2, √2/2 and 1. Four negative material terms. All 14 entries of the field-held junction kernel are 1 |
| [Cell rechart](../rotation.json), two orders of perpendicular half-turns | Geometric columns +1. Weak code on the lower single −1. Charge after the first half-turn 0 |
| [Charge-keeping lifts](../../premises/spin_and_exchange/charge-average.json) | 4 of 120 |
| [Weak-lift record](../../row_02/defect_comparison/electron_decision/spin_measurement/weak-lift.json) | 144° of analyzer angle per turn of 72°. Measured ratio 0.3847809997981565, joint 99% interval 0.36444 to 0.40573. Exact value for the weak pair 3/2 − √5/2, for spin one half 3/2 + √5/2 |
| [Six-ring directional reader](../../experiments/charge_turn_collision/result.json), Level 202 | Opposite mismatch at updates 0 to 6: 3, 8/3, 20/9, 473/243, 4339/2187, 14852/6561, 151687/59049 thirds. Axis control 0, polar control 1 |
| [Booked transport](../../experiments/sky_turn/sky-turn.json), two orders | +1 on 180 of 180 |
| [Paired weak signs](../../row_04/release-certificate.json), Level 202 | 21 pairs, 8064 opposite-sign reads, singlet bound 0.970414 per pair |

## Controls

| Control | Requirement | Outcome |
|---|---|---|
| K1, planted record of type 2 | Reads −1 after one sky turn and +1 after two on the same path meter at 12 ports, and its Bloch vector follows the port map of the vertex turn | Passes: 12 of 12 and 12 of 12 |
| K2, polar control | The colour level perpendicular to the port axis reads cos(j·36°) | Passes: 12 of 12 |
| K3, registered replica | The vertex turns and generators equal the float replica of `make_tables.py` within 1e-12, and all 120 lifts carry the certificate port map with unit determinant on both blocks | Passes: 120 and 120 |
| K4, fixed-charge reader | At least one half-turn lift fails the fixed-charge reading | Passes: 28 of 30 fail it |

K1 shows that the path meter resolves a full-turn sign on this cell. The tests repeat the readings with a float second method on the replica of `make_tables.py`: the counts 74 and 44, the four counts of P, the generator spectrum, the charge-keeping half-turn and its relift.

## What the result decides

**Clause 1, the full-turn sign.** A −1 after one full turn with a return after two is shown on one preparation: the lower single under two applications of a half-turn recharting about the single two-fold axis that keeps the lower line. The planted record reads −1 on the same word, so the word is one full turn. The double and the colour levels read +1. The turn is a declared recharting: a word of 14 or 16 vertex turns that the controller books. Inside the first word the probability that the arm reads −e falls to 1/4, so the stock is the charged single only at the ends of the half-turns.

The sign is fixed by the lift. Four readings show it.

- The registered family about every port axis reads +1 after one full sky turn, with the exact series of the polar control. Five registered vertex turns are the identity. The planted record reads −1 there.
- Among the 56 words that the planted record reads as an odd number of full turns, the lower single reads −1 on 46 and +1 on 10. Among the 62 that it reads as an even number, the lower single reads −1 on 28. The lower sign equals the planted sign times −1 to the number of booked vertex turns on all 120 words. The registered vertex turn is the lift whose fifth power is +1.
- The half-turn relifted by a central exposure of the port sum has the same port map on all twelve generators and reads +1 after two half-turns. No word of registered pulses is exhibited for the exposure at 45°. The exposure at 90° equals a certificate word.
- The sign is −1 on both weak levels, the neutral upper single included, and +1 on the colour levels and on the double. It is the central element of the weak block, exp(iπ·6Y). The Lean theorem [`no_universal_fermion_minus_one`](../../../../../../Lean/Screen/Z6Descent.lean) states that no element of the central parameter table acts by −1 on all five matter multiplets.

A two-valued reading of the row depends on the class of the turn alone. This reading takes both signs within one class. It depends on the supplied word, as the reading of row 14 depended on the supplied placement ([audit of 10 December](../../AUDIT_20261210.md)).

**Clause 2, the exchange sign.** The filed junction record reads +1 where the row asks for −1. Two independently heralded lower singles exchanged through the field-held junction leave every seam and face reading unchanged and read 8192 bright of 8192. The reader resolves a sign: a calibrated path minus turns the same panel to 8192 dark. The +1 is the unit amplitude that the law books for a swap: all 14 entries of the junction kernel are 1. The four negative terms belong to the strict write. They carry the antisymmetry of the two unlike halves of one birth, charges 0 and −e, and are no exchange of two charged cores. The exchange clause is answered adversely, by a declared amplitude.

**Clause 3, the half turn.** No dynamics selects a half turn. On the code the weak block of the half sky turn is −I at every port, so every state of the weak pair returns and none lacks the reading. The charged single has the series of the polar control at every step. The one native reading on file is adverse: on the six-ring of Level 202 the signed disturbance of a birth fails the half-turn return at all seven updates, while the reader returns 0 on the planted axis pattern and 1 on the polar pattern.

**Row 06.** The generator of the registered turn reads +1 and −1 on the weak pair in the unit in which it reads +1, 0, −1 on the colour triple. The weak block of the vertex turn has trace −1/2 + √5/2, where a record of magnitude 1/2 has 1/2 + √5/2. The filed weak-lift record agrees: its ratio 0.385 lies at the weak value 3/2 − √5/2 and its interval excludes 3/2 + √5/2. The single vertex turn does not keep the charge. No reading of J = ℏ/2 on the charged single's record exists on the registered code.

**Grades.** The record proposes Open for row 07: no clause of its observable is shown as a reading that depends on the turn or on the exchange. The record proposes Open for row 06. Every reading of this test comes from declared pieces, the port generators and the lift words, so the expected OpenWave mark is under construction.

**The strongest case for Partial on row 07.** The weak pair carries a faithful two-valued code of the 120 rechartings, and with the other lift of each vertex turn (the registered turn times the word of T4) the lower single would follow the planted record on every word. An auditor can cite row 12, where a declared table read back carries Partial. The answer of this record: which of the two lifts is the turn is the declaration in question, the registered one reads +1 on a full turn about a port axis, the sign marks the weak pair with its neutral member, and no native service performs the turn. Where a grade depends on that split the lower grade is taken.

**What would move the rows.** For clause 1, a generator of the sky turn that reads ±1/2 on a record at fixed charge, forced by a requirement outside the lift table, or a native service that turns a code and returns the sign. For clause 2, a swap amplitude that the process produces. Each is a changed or extended law with its own construction.

## What is not addressed

- Native records. No release data, no Level 202 reading and no Collider run enters this test. The filed records above are read from their receipts.
- The exchange clause is read on the filed junction record and is not recomputed. The junction exchange on a filled reference (experiment E07b of the [row 07 sheet](../../solutions/row_07.md)) is outside this test.
- Turns of R's decoded directions over several cells, and a coherent seam register.
- The closed-cut readers. No operation of this test acts on a seam.
- A word of registered pulses for the central exposure at 45°.
- Words outside the 120 certificate words, and exposures at angles other than multiples of 36°.

## Replay

From the repository root:

```sh
export OPENBLAS_NUM_THREADS=1
~/.pyenv/versions/3.13.7/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_07.turn_sign.turn_sign --verify
~/.pyenv/versions/3.13.7/bin/python -B -m pytest -q -W error -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_07/turn_sign
```

`--verify` recomputes every reading, compares it with [`turn-sign.json`](turn-sign.json) and writes nothing. `--write` stores the receipt. The four filed studies of row 07 replay with their own `--verify` modes ([row 07 studies](../README.md)).
