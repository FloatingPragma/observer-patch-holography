# Row 25 · Mirror record of one strict birth under the field's own ticks

**Verdict ODD on the pre-registered criterion. The record proposes Open for row 25, expected OpenWave mark 🚧.** On two owners and one seam, the registered strict write followed by n ticks of the electric factor of declaration c4 gives two groups with mirror-copy apparatus different counts on the modelled pair-and-link meter at every tick n ≥ 1: 1,104 of 9,952 entries, for both mirrors, both preparations and both end classes. At tick 0 and at the balanced incident flux no entry differs on any reader, so the strict write itself gives both groups the same counts. The registered joint meter reads the same numbers in both groups in every state and cannot register a reflection. No neutron and no proton is identified, and no conversion is shown.

[Pre-registration](prereg.json) · [Receipt](mirror-record.json) · [Computation](mirror_record.py) · [Tests](test_mirror_record.py) · [Mirror record of the strict birth](../../experiments/mirror_birth/README.md) · [Solution sheet](../../solutions/row_25.md) · [Row record](../README.md)

## The row, clause by clause

The test of the benchmark reads "n → p + e + ν̄, parity-violating (needs a neutron)" ([`MODELS.md` at `43a8491`](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#simplest-test-per-criterion)). The [criteria file](../../../../../evaluation/openwave_criteria.json) states the requirement as "Resolve neutron decay into a proton, an electron and an antineutrino, and measure parity violation."

| Clause | Readings of named observers | What the primary records show | Standing |
| --- | --- | --- | --- |
| 1. A neutron and a proton as identified states | A herald owner records a neutral composite of three colours with a light-flavour record and starts its clock. A receiver records a composite of charge +e with the proton record. | [Row 13](../../row_13/README.md) prepares a neutral and a charged three-tag composite on commissioned sources. Its labels u and d "denote charge classes of the preparation", and the light flavours are unresolved. [Row 14](../../row_14/placement_selection/README.md): the material meter selects no sign of the charge profile of the neutral composite (the least mean on 13 of 28 placements, 9 of one sign and 4 of the other). No neutron is identified. | Not shown |
| 2. The conversion with a charged and a neutral light product | Receivers record the +e composite, a stock of charge −e and a neutral, each joined to the herald by a receipt, on the herald's clock. | No record converts the neutral composite into the charged one. The [row record](../README.md) parks a supplied three-colour stock of charge +1 beside a strict formation and reads +1, −1 and 0 with no neutron, which is a control. The audit of 10 December reads the same strict birth for [row 24](../../AUDIT_20261210.md): "No parent is identified". | Not shown |
| 3. Parity violation | Two groups whose apparatus are mirror copies read different counts on the process, each on its own clock. | The [mirror record](../../experiments/mirror_birth/README.md): none on the strict write, the booked exchange and the booked turns. This record: a difference under the field's own ticks on a modelled meter, none at tick 0, none at the balanced flux, none on the registered meter. | Not shown for the weak write |

Replays of the receipts behind the table: `entropy_control --verify` and `enclosure --verify` of row 25, `placement_selection --verify` of row 14 and `native_channel --verify` of row 08 each exit 0. `outcome_law.py` of the mirror record, run on a scratch copy of its folder, reproduces every number of [`outcome-law.json`](../../experiments/mirror_birth/outcome-law.json). The SHA-256 of `SPEC.md` in that header differs, since the text of the specification changed after the receipt was written.

## What the mirror record found for the parity clause

**Which reading changes under reflection.** None in the mirror arm. With port labels, analyzer axes, turn axis, turn sense, collar orientation and flux sign reflected together, 0 of 258,752 static entries and 0 of the 157 registered turn trials differ, for both mirrors and both preparations. A second arm keeps the exposure sign of every turn. There the terminal pair correlations change on 24 of 24 single turns (Z at A with X at B, and Z with Y) and on 120 of 132 ordered pairs. Its named reading is equal signs with probability 0.287337 in group 1 and 0.712663 in that arm.

**A record of the registered write, or a convention.** A convention of the arm. The same-exposure arm equals the native arm with every turn inverted, on all 24 single turns and all 132 ordered pairs: it compares a turn with its inverse. The turn is a booked setting, and the registered frame-to-turn rule is "an intervention on the carried code". A mirror copy of the apparatus reverses the sense of a turn. The registered write has the real amplitudes +1/2 and −1/2 and gives both groups the same counts. The mirror record classes the difference as "supplied by construction" and credits no part of the premise with it.

**Mirror-symmetric controls on the same instrument.** They exist and they pass: the idle trial (0 of 1), turns of dwell π in both arms (0 of 157), the proper half turn about the electric axis (0 of 1,413 entries), and the booked exchange inside every registered trial. The nulls can fail: a mirror arm with unreflected weak axes differs on 144 trials, one with two exchanged ports on 44, and a planted phase is resolved by the pair-and-link meter (1,104 of 9,952 entries).

## Question

The mirror record names two comparisons that it left unrun on two owners and one seam. The first is an unbooked operation of fixed sense. The electric factor of declaration c4 of the [specification](../../../SPEC.md) advances the phase between the two weak terms of a strict birth once per tick of an owner, and no setting of an apparatus reverses a tick. The second is the registered pair-and-link meter under a mirror with a planted phase as its positive control. Do group 1 and group 2 read different counts on either?

## Observers and readings

- **Object.** Owners A and B joined by one seam. Preparation DV holds a double at A and a vacancy at B, and VD the loads exchanged. The incident outward flux f of A is 0, 3, −3 or 17 thirds of e.
- **Process.** The registered strict write `repair_terms`, then n ticks, n = 0, 1, 2, 3, 6, 12, 24. One tick of an owner is one committed record (c6) with one field step per comparison round (c3). No face borders the seam, so the face step changes no reading, and the step's implementer on the seam is the electric factor of c4: a completed term whose seam flux reads E thirds of e is multiplied by exp(−i (h/κ) E²/2), with h = 1/3 and κ = 18. The two weak terms carry different flux. After n ticks the term (lower at A, upper at B) carries the phase χ_n relative to the term (upper at A, lower at B): n(3 + 2f)/36 radians for DV and n(2f − 3)/36 for VD.
- **Group 1.** A and B with the native settings. Each reads the collar and one of 36 analyzers on its stock (24 internal blades, 12 port-frame analyzers H_p) with outcomes +1, 0 and −1. The ticks are counted on A's own record clock, and B holds the same count by c3.
- **Group 2.** The mirror copy as the mirror record defines it: port labels relabelled by mirror x or mirror y, every analyzer replaced by its image under the solved antiunitary code map, collar and flux kept with the seam ends kept or reversed with the owners exchanged. Group 2 counts its own ticks forward, and its terms carry the factor of their own flux.
- **Reader M.** The pair-and-link meter as the mirror record models it: two terms interfere when their flux difference equals the charge difference at A. The sharp and the unread seam reader are read beside it.
- **Reader R.** The registered joint sign comparison `joint_sign_effects` of [`flux_phase.py`](../../row_04/flux_phase.py): the same weak axis X, Y or Z at both owners, with the outcomes opposite, equal and outside weak.
- **Exact step.** With z = exp(iχ) on the term (lower at A, upper at B), every entry of an outcome law is a + b cos χ + c sin χ. The coefficients are exact, from the laws at z = 1, −1 and i with a check at z = −i. χ_n is an exact rational number of radians, and a nonzero rational is no multiple of π. An entry with equal a and b in both groups therefore differs at tick n exactly when its c differs and χ_n is nonzero. All decisions of this record are of that kind, and none is numeric.

## Criteria

Fixed in [`prereg.json`](prereg.json) before any outcome was computed. Its SHA-256 `afdd84afbe55cd8aed08ede42241c6a9cb4b678b7209af9918633623afedaf0d` is held by the script, by the receipt and by the test.

- **ODD:** the instrument checks I1 to I4 pass, and on reader M at least one entry differs between the groups at a tick n ≥ 1, at a flux of the menu, for one of the mirrors.
- **EVEN:** the checks pass and no entry differs on reader M at any tick, flux, mirror, preparation and end class. This outcome counts against the row: it would stop the unbooked route of link 4 beside the booked turns.
- **VOID:** an instrument check fails.
- **Grade rule.** The parity clause counts as shown in part only if a reading of the weak write itself differs between the groups: a difference at tick 0, or at the balanced flux, where the write is unchanged and the two placements of the charge carry equal field energy. A difference that is present only where the two placements differ in field energy is a reading of the electric factor on the pair that the write leaves. By the threshold that sent rows 14 and 22 to Open it does not depend on the conversion that the row names.

Known before the run, from the filed records: the static null of the mirror record, its planted-phase control C2, and the form of the electric factor. A difference on reader M at a nonzero phase was therefore expected. The run decides the counts, both mirrors, both end classes, both preparations and the controls.

## Result

Phase per tick in radians:

| Preparation | f = 0 | f = 3 | f = −3 | f = 17 | Balanced flux |
| --- | ---: | ---: | ---: | ---: | ---: |
| DV | 1/12 | 1/4 | −1/12 | 37/36 | 0 at f = −3/2 |
| VD | −1/12 | 1/12 | −1/4 | 31/36 | 0 at f = 3/2 |

Group 1 against group 2, per mirror (x or y), preparation (DV or VD) and end class (kept or exchanged). The eight combinations give the same counts.

| Reader | Entries | Entries whose a or b differs | Entries whose c differs | Largest difference of c | Entries that differ at tick 0 | Entries that differ at every tick n ≥ 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sharp flux | 12,544 | 0 | 0 | 0 | 0 | 0 |
| Seam unread | 9,952 | 0 | 0 | 0 | 0 | 0 |
| M, pair-and-link meter | 9,952 | 0 | 1,104 | 1/4 | 0 | 1,104 |

On reader M the largest difference at tick n is (1/4)|sin χ_n|: 0.020809 at tick 1 and 0.210368 at tick 12 for DV at f = 0. All 192 cells of the menu with n ≥ 1 (two preparations, four fluxes, six ticks, two mirrors, two end classes) read 1,104 differing entries.

Named reading, DV at f = 0, mirror x, reader M. Group 1 reads port-frame analyzer 1 at A and 4 at B, group 2 their images 7 and 2. The outcome is that both weak lines click, with probability 1/4 − (√5/20) cos χ + (√5/10) sin χ in group 1 and the same with the sine term reversed in group 2.

| Tick on A's clock | χ | Group 1 | Group 2 | Group 2 with the clock reversed (no apparatus) |
| ---: | --- | ---: | ---: | ---: |
| 0 | 0 | 0.138197 | 0.138197 | 0.138197 |
| 1 | 1/12 | 0.157197 | 0.119972 | 0.157197 |
| 2 | 1/6 | 0.176841 | 0.102650 | 0.176841 |
| 3 | 1/4 | 0.196994 | 0.086351 | 0.196994 |
| 6 | 1/2 | 0.259086 | 0.044680 | 0.259086 |
| 12 | 1 | 0.377751 | 0.001434 | 0.377751 |
| 24 | 2 | 0.499852 | 0.093202 | 0.499852 |

Over the 144 pairs of port-frame analyzers (mirror x, DV), this reading differs between the groups on 104 pairs, by at most 0.037225 at tick 1, 0.376317 at tick 12 and 0.406650 at tick 24. Of the 1,152 entries of those pairs, 832 differ in c.

**Reader R.** Opposite signs on X and on Y have probability (1 + cos χ)/2 and on Z probability 1, with c = 0 for every outcome. Both groups read 0.998265 at tick 1, 0.770151 at tick 12 and 0.291927 at tick 24 on X and on Y. The joint effects of the mirror copy equal the native effects for both mirrors and both preparations, so R returns the same number in both groups for every state.

## Controls

| Check or control | Expectation written beforehand | Outcome |
| --- | --- | --- |
| I1, tick 0 reproduces the mirror record | 0 differing entries; 12,544, 9,952 and 9,848 entries with the ends kept | Pass: 0 on all 12 rows and both end classes, counts as filed |
| I2, the decomposition returns the filed planted phase | 1,104 of 9,952 at χ = π/6, largest 1/8, every entry equal to the direct law | Pass: 1,104 of 9,952, 0.125, 0 mismatches |
| I3, a weakened mirror arm is flagged | 896 of 9,864 entries with the images of port-frame 1 and 5 exchanged | Pass: 896 of 9,864 |
| I4, a proper relabelling reads no difference | Half turn about the electric axis: a, b and c equal on every entry | Pass: 0 of 9,952. With its clock reversed that copy differs on 1,104 |
| K1, readers that resolve no phase | Sharp and unread: b = c = 0, no difference at any tick | Pass: 0 and 0 |
| K2, balanced flux | Equal E² on both placements (±3/2), χ = 0, no difference. An identity given I1 | 0 for DV and for VD |
| K3, reversed-clock arm | Zero differences exactly when the law keeps the mirror combined with clock reversal | Pass: 0 entries, against 8,832 in the eight forward comparisons |
| K4, one-term processes of the same law | Quiet service on (upper, lower) and on (lower, upper), booked exchange of (upper, lower): no difference at any tick on three readers; the weakened arm has to differ | Pass: 0 tick-dependent entries, 0 differences, 1,284 on the weakened arm for each |
| K5, changed laws on the same instrument | Conjugate projectors: every difference of c the exact negative. Exchanged frames: reported | Pass: 832 of 832 exact negatives. Exchanged frames: 320 exact negatives, 512 other values, 0 equal |
| K6, positive control of reader R | If no planted reading differs, R is recorded as blind to a reflection | 0 of 18 planted readings differ per mirror and preparation: R is blind, and its null carries no information |

The test file recomputes the named reading, the 144 port-frame pairs, the reversed clock, the half turn, the balanced flux, the weakened arm and the conjugate law in floats from the registered frames, with no code of the computation. It finds mirror x, mirror y and the half turn as the port relabellings that reflect the x coordinate, the y coordinate, and both, of the weak frame.

## What the result decides

**Link 4 of the solution sheet.** The record that the sheet asks for exists on the declared construction of two owners and one seam: with each group counting its own ticks forward, port-frame analyzers on the pair-and-link meter read different probabilities in the two groups. The sense comes from the phase advance of the electric factor. The mirror alone is no symmetry, and the mirror combined with clock reversal is one (K3). A proper relabelling behaves the opposite way (I4). The booked turns of the mirror record have the same structure with the exposure sign in the place of the clock, and there the apparatus can reverse the sign.

**The grade.** By the rule fixed beforehand the record proposes **Open**. No reading of the weak write differs: 0 entries at tick 0 on every reader, and 0 at the balanced flux, where the write is unchanged. The difference follows the field energy of the two placements of the charge. It reverses between f = 0 and f = −3 with the sign of 3 + 2f, and any source of the same two placements in superposition would read it. This is the test that sent rows 14 and 22 to Open: the measured part does not depend on the property that the row names.

**The strongest argument for a Partial.** The register grants Partial for one clause on a restricted preparation. Row 08 holds Partial on a native event with no identified positron, and row 12 on a reading fixed by a declared table, so neither a missing identification nor a declared piece blocks a local Partial. By the maintainers' answer a row scores its reading and no route is required, and the reading "mirror-copy groups read different counts on the pair that the law's weak write leaves" is obtained here.

**Why the record does not follow it.**

1. The test names its condition, "needs a neutron". Its reading is the decay of an identified neutron, and the audit holds row 24 at Open on the same strict birth because no parent is identified.
2. The write contributes a mirror-symmetric pair. The handed term appears only with a field-energy difference and vanishes with it.
3. The mirror is a relabelling of ports. On the weak levels it acts as a reflection of their Bloch directions, which only an antiunitary code map implements. Every reading that is odd under it is odd under clock reversal. What the two groups read is the sense in which the phase between the two charge placements advances. No spin and no direction of release is read, PR-47 is open, and the sheet records that 205 Level 13 pair readings reject the weak axes as spatial spin axes.
4. Reader M is a model of one sentence of the specification. The registered joint meter is blind to the difference.
5. The electric factor on a bridge seam, its sign, κ, the tick, the frames and the class of mirrors are declared. This sets the expected mark at 🚧 whatever the local grade.

**The registered meter.** The mirror record names "the registered pair-and-link meter on the birth seam, read in the native arm and under mirror x, with the planted phase of C2 as its positive control" as the smallest record against its strongest alternative reading. That control cannot pass. R reads one axis at both owners, every reading of it is even in χ, and its mirror copy is itself. A joint reader with different analyzers at the two owners is needed. The test file checks that X at A with Y at B has a correlation of magnitude |sin χ| that reverses when the two axes are exchanged.

**What would carry a Partial on the parity clause.** A reading of the write itself that differs between the groups on a registered reader with unequal analyzers, or a spin record of the charge −e product whose reading correlates with its direction of release when every setting, clock sense excluded, is reflected. Clauses 1 and 2 wait for the identified composites of rows 13 and 14.

## Not addressed

- Clauses 1 and 2 of the row: no neutron, no proton, no conversion.
- The attachment of the weak grading to a spatial spin (PR-47) and any direction of release.
- A seam that borders a face. On the complete spheres the Collider's pair instrument reads the phase advance of a strict pair per record for pairs off a bridge seam ([five instruments](../../experiments/README.md#five-instruments-on-the-complete-small-spheres)). The two-owner seam is a bridge seam, where c4 assigns the factor by its locality assumption.
- The complete Level 2 sphere, where the gateway slot order and the pointed charts are orientation records that two owners and one seam do not hold, and the third receiver of the design.
- The registered held-code detector with its reference arm.

## Replay

Release `20261203-electric-seams-v1`, manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The receipt holds the SHA-256 of its 13 inputs. From the repository root, with NumPy, SymPy, mpmath and SciPy, about one minute:

```sh
python -B model/candidate_laws/reciprocal_seam/openwave/row_25/mirror_record/mirror_record.py --verify
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_25/mirror_record
```

`--verify` recomputes every number and compares it with the receipt. It writes nothing. `--write` regenerates the receipt and `--summary` prints the two main tables. The script stops if a sentence of c2 to c6 that the process rests on is missing from the specification.
