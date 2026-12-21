# Unison Induction

**Can observers weigh the excitation whose charge they measure?** In this
candidate a return experiment reveals both a signed current and a relative
phase. An isolated excitation gives a sharp counterexample to weighing it
by that phase. Removing the free turn leaves every reading unchanged in
that experiment. The final law remains open.

[Spindle](../unison_spindle/README.md) is the reference law and
[Loom](../unison_loom/README.md) is its control. Induction uses their
repair and field machinery with a different carrier, electric meter and
capture rule. The measurements below belong to Induction. The preparation
supplies a single excitation. It establishes neither an electron nor a
proper clock.

## 1 · Substrate

[The law](LAW.md) specifies how a crossing writes an extra unit of flux
and how the meter changes the amplitudes for later crossings. A deposit
ends motion but keeps the charge. The flux can retain evidence about
the route even when both alternatives reach the same home.

On 12 ordinary Level 0 and six ordinary Level 1 bookings, eight openings
admitted a source at home 0. Seven reached a detector. The exception
settled without a capture (Level 1, seed 29011002). Spindle and Loom
ran separately on all 18 bookings with matching initial loads. Their
contact words and field tapes agreed with each other. These are controls
for repair and delivery only.

## 2a · Observer measurements and effective quantum fields

### Does a free phase govern isolated motion?

Give home 0 a double load, home 11 a vacancy and every other home one
unit. Launch one carrier at 0. Leave all offers and ballots alone.
There is at most one double and one vacancy throughout repair. The
only contact that splits an amplitude requires two doubles or two
vacancies. Every occupied branch therefore follows one route, even when
a saturated link blocks a crossing.

On one route the free phase multiplies the whole amplitude. The electric
meters and capture projectors are diagonal. All outcome probabilities,
including those that set later appointments, are invariant under that
multiplication. Reversing the charge instead negates every extra flux.
It preserves the allowed crossings. Both opening offers on a link shift
by the same amount, so their order is unchanged. Induction over the
reports proves identical motion for the two signs under matched noise.
The electric readings can differ.

In 32 matched triples on Level 0, removing the turn left all readings
and seals identical. Reversing the sign changed electric readings in all
32 and left every contact word, visit order and capture unchanged.
This comparison of coupled runs is a calculation on the law. An observer
receives only its own run. The proof covers arbitrary ballots in this
sector and the specified instruments. It excludes a free-phase or
charge-sign effect on this motion. It leaves motion with a coherent
choice of routes open.

### What changes when the excitation has two paths?

The [apparatus](apparatus.py) gives homes 0 and 6 two units each,
launches at 0 and sets comparator polarities. At their first encounter
the two homes share the amplitude. One alternative stays at 6. The
other returns to 0 via 4. Home 4 can request an earlier appointment
with 3. That changes the difference in the number of holds while keeping
the two transfers. A longer route visits 3. A fourth goes around a ring
and returns by 1. The clock variable is the phase per hold, in radians
modulo a full turn.

Home 0 uses its three incident meters before capture. The two possible
destinations supply a second cut on the same releases. On 1,024 early
launches the mean launch charge was −1.003 and the receiving estimate
was −1.046. Their four standard error half widths were 0.265 and 0.375.
The closest allowed charge was −1. The phase estimate was 2.701.
With both fixed, the predicted deposits at 6 beat a fair split by
325.44 natural log units over 2,048 withheld launches. Using the
law's phase of 2.742 gave 330.41.

| Launch and route | Releases | Holds on first arm minus second | Deposits at 6 | Conditional expectation |
|---|---:|---:|---:|---:|
| Negative, early | 1,024 | −1 | 524 | 523.49 |
| Negative, ordinary return | 1,024 | −2 | 468 | 511.58 |
| Negative, long return | 1,024 | −4 | 499 | 514.10 |
| Negative, ring | 768 | −4 | 397 | 384.00 |
| Positive, early | 512 | −1 | 251 | 247.82 |
| Neutral, early | 256 | −1 | 21 | 25.89 |
| Free turn off, early | 512 | −1 | 238 | 244.32 |
| Coherence erased, early | 512 | −1 | 256 | 256.00 |

**The ordinary return had a deficit.** The count fell 3.30 standard
deviations below prediction. Convolving the Bernoulli factors and
doubling the smaller inclusive tail gives 0.001095. A separate repeat
of that preparation with 4,096 fresh bookings gave 2,054 against
2,040.87, with a tail probability of 0.6314. This repeat tests the
deficit after seeing it. It cannot certify every conditional prediction.

Across the three original negative retracings, the phase estimate was
2.735 with one retained arc from 2.677 to 2.794. A common shift per
pair of transfers lost at least 776.87 log units on the first two
routes. Omitting the meter disturbance lost 406.14 on all three.
Averaging over the readings lost 81.76 and dropping the flux rotation
lost 21.39. On the ring, ignoring the surviving circulation cost 72.18.
On erased launches, using the coherent prediction cost 155.72.

### Can a third home see the phase through its electric meter?

A separate preparation routes the output from 6 to 15. A randomized
half turn at the contact between 3 and 4 preserves the local offer mean
and polarity. On a charged line it interchanges the predicted output
probabilities. Home 15 uses just its own three electric closes on its
third report. This read precedes sharp capture. A second load pair keeps
repair active for three further reports. The second estimate averages
seven readings including the first. Neither uses the slot answer.

| Preparation | Releases | Log evidence for phase response, first reading | Seven readings |
|---|---:|---:|---:|
| Negative | 3,072 | 13.90 | 88.04 |
| Positive | 768 | 3.99 | 28.78 |
| Neutral | 512 | 0 | 0 |
| Coherence erased | 768 | −5.44 | −30.85 |

The [randomization comparison](LAW.md#electric-reading-at-home-15)
uses a threshold of log 1,000, about 6.91, for each test. The first
positive reading falls short. The neutral predictions coincide exactly.
The seven readings favour erasure over coherent transport on the erased
preparation by 25.28 log units. The two columns overlap. Adding their
scores would count some evidence twice.

## 2b · Emergent consensus universe

Homes 0 and 6 each receive the addressed histories and verify their own
seals. Home 15 does the same on the relay releases. They match encounters
by the two endpoint histories and the ordered visits. The forecast
withholds the final encounters and answers from a settled record.
It tests a conditional prediction. It does not show that an observer
had all the inputs before the encounter.

The experiment supplies the paths and the pulse control. It gives no
independently timed distance or speed. The contrast counts different
local exposures. Neither a timelike interval nor a value of rest energy
follows. [The remaining physical comparisons](LAW.md#what-could-weigh-the-carrier)
require a change in how the excitation moves.

## Replay

Use the repository Python dependencies, Node and a clean checkout of the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the linked commit. Set `LDC` to that directory. Run from the OPH root
and choose fresh output directories.

```sh
python -m model.candidate_laws.unison_induction.release --collider "$LDC" --out example
python -m model.candidate_laws.unison_induction.release --collider "$LDC" --out full --full --workers 7
python -m model.candidate_laws.unison_induction.audit full
python -m model.candidate_laws.unison_induction.isolated "$LDC" isolated
python -m pytest -q model/candidate_laws/unison_induction
```

The example pairs two settings on the same noise at seed 2000545.
The two forecasts are 0.79045 and 0.20955. The deposits are 1 and 0.
The first electric readings agree at −0.97506. A single reading can
miss the distinction. The example contributes to no score.

[Bookings](study.py) specify every full run. Each archive contains the
opening, active reports, commitments and final delivery. The Collider
executes each forward load pass. Python executes the field, carrier,
meters and memory. Reversing the disjoint service order with NumPy
must reproduce each complete sample byte for byte in the same environment.
The [independent calculation](paths.py) instead enumerates paths and
multiplies oriented link matrices from the received prefixes.

For Induction, Crossing, Work, Carry and Twin the experimenter supplies
the law and the choice of carrier and detector. The seals verify the
delivered records. Two rules that produce identical packets can give
the same seals. The [archive audit](audit.py) replays each Induction
booking and its ordinary controls from the specified seed and settings.
It checks the contact words and detector outcomes exactly, allows an
absolute difference of $10^{-8}$ on meter readings across builds and
verifies each seal against the original readings. The replay uses the
seed only to check the archive. The observer forecast uses the packets.

The local full release has 14,902 settlements including the 54 ordinary
controls. With NumPy 2.3.5 its manifest SHA-256 was
`2612d1fbe6f6d4f2914a2fa7ddef50854334fbbd6a7cbe5ac54017ddc766fead`.
The 96 isolated runs have a separate manifest SHA-256 of
`66b9f139fcdcda7930fa9afb07718bad468de1201029c4ab67f24dc5a8aa5764`.
Those hashes identify local archives. ZIP timestamps, worker partition
and floating point libraries can change them. Compare the readings and
scores on a fresh replay.
