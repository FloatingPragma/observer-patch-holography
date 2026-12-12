# Two interference measurements compare local clocks

On the Level 202 aperture, either listener alone has at least 21 ways to
explain two fringe sizes. Comparing their results fixes both sampling
intervals and the common field step in all 64 timing tests, with or
without added noise. One phase comparison then predicts 31 others.
A charge relay links the two listeners where a free signal cannot cross.
The threshold for noticing that relay changes its apparent delay by
a factor of five.

[Design and prior knowledge](DESIGN.md) · [Pulse and fringe records](records.json) ·
[Phase and relay records](controls.json) · [Exact uniqueness](ALIASES.md) ·
[Collider catalogue](https://ldc.floatingpragma.ai/catalogue.html#modes)

## Which clocks and signals?

The [changed preparation](../../../particles/observer_census/free_modes/README.md)
has a sharp lower stock at the first end and an upper stock at the
second end of each of two contacts. Shot 829 at seed 2026120202
preserves the two initial charges compared to the reference. These
simulated follow-ups use the same closed 27-hexagon aperture at Level
202, radius 3,000. The [acquisition](acquire.py) checks the mounted
release `20261203-electric-seams-v1`, run `level202-r3000`, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The chart, opening and samples belong to that instrument. Its exterior
face currents are closed. These are calculated records on matched
copies. The commissioned circuits and receivers have no archived run.

| Receiver pair, by offset | Source contact | Signal used to set the clock | First change from sharp opening | First over 0.1 third |
| --- | --- | ---: | ---: | ---: |
| Isolated 1597173337–1597173339 | 14, 1597173337–1597173342 | λ = 6 | −1/3 at count 1 | 1 |
| Connected 1597173384–1597173432 | 91, 1597173434–1597173435 | λ = 7 | −1/27 at count 2 | 3 |

Each station compares one output of a balanced interferometer with
its complementary output on fresh preparations. The controller can
supply a coherent choice of parked or exchanged charges, erase the
route record and vary the phase at recombination. The station
records the difference between the maximum and minimum blank
probabilities. We use computed probabilities, with no trial-count
claim. The two stations can pool their records after the tests.

The [declared c3 schedule and c6 clocks](../../../SPEC.md#declared-construction)
give the stations continuing local records during the free waits.
A mark means every s-th such record at Isolated and every t-th at
Connected. The decoder receives neither integer. No shared time
zero enters it. Constant spacing at each reader, a common positive
field step, and the calibration of these two lines are supplied.
The booking lists are preparation and readout, with no free step
inside a list. Their duration in physical units is unspecified.
A long program assumes continuing records beyond any sealed journal.

## What the measurements decide

* At one record per mark the loss ratios are **10/3 and 29/9**,
  as [predicted for these lines](../../row_23/noise_control/README.md).
  Each line by itself admits 21 to 26 explanations over the tested
  spacings. The [decoder](read.py) identifies the unique pair of
  integers and a single interval for h² containing **1/9**, of width
  at most 1.67 × 10⁻¹¹. The 64 spacing pairs, each from 1 through 8,
  are recombined with four choices of noise. They reuse the same
  scans. Changing a spacing from 3 to 4 changes the recovered value.
  Changing h to 2/5 gives intervals containing 4/25 with widths below
  8.58 × 10⁻¹¹. Mixing one line of each rule at unit spacing fails.
  All third log losses on the registered rule agree within 4.28 × 10⁻¹¹.
  [Exact probabilities](ALIASES.md) separate arbitrary positive integer
  spacings at h = 1/3. With finite resolution, large winding aliases
  require a bound on the allowed spacings.
* At one record per mark, a single Isolated comparison gives a phase
  scale of **1/6 per squared circuit weight**, twice the single-transfer
  convention of the [other aperture](../../row_23/noise_control/PROOF.md).
  The negative phase angle of a second write on Connected is −1.616519
  radians on the principal branch. Restoring one full turn gives
  4.666667 radians. The same scale predicts both backgrounds at both
  readers through eight waits within 2.01 × 10⁻¹¹ radians modulo a turn.
  This is a numerical residual. Inserting a 5% change at Connected
  displaces the first angle by 0.2333 radians and fails the 0.00001 gate.
  The measured scale concerns the action of these circuits. A varying
  interaction at a physical size measured on the lightest charged
  excitation is a separate premise for OW-23.
* With both sources varied separately, combining their changes,
  reversing the joint pulse and removing it give the predicted signed
  responses. The [independent check](check.py) reconstructs all 24
  sampled changes at both listeners from the known contact geometry,
  signed opening, zero magnetic change and 1/9 in the inferred interval.
  The sharp instrument resolves times relative to a marked release on
  matched copies. The sample count is not a reading in seconds.

## Where the free pulse stops

Contact 14 belongs to face 2. No edge of face 2 touches any other
active face. The free update changes a seam through just its incident
faces and each face through its own seams. Induction gives exactly
zero change at Connected for any pulse confined initially to this
isolated face and its rim. This restriction holds for all waits on
this closed chart. The enrolled owners themselves can exchange
messages. The shortest path between the first two receiver owners
takes 16 contacts. Silence in the electric comparison cannot supply
a separation.

To cross the gap, owner 1597173337 exchanges the two stocks on
contact 14 or parks them. The same three bookings then run on both
copies. Contacts 21, 19 and 11 carry the charge difference along
1597173342 → 1597173343 → 1597173340 → 1597173334.
The signed opening difference in thirds on 14, 21, 19 and 11 is
(+3,+3,−3,−3). The intermediate stocks can be arbitrary if they
agree across copies. A full exchange moves their difference by
permutation. Neither of the first two common bookings reaches a
seam with an active face in the second sector. This is minimal
among sequences of identical whole exchanges in the two arms.
Neither original endpoint lies within one contact of any owner of
that sector, and touching an owner requires one more exchange to
drive a seam inside it. The conclusion concerns open-loop exchanges
after the source choice, without any controller reading that choice.

| Threshold for absolute change at Connected, in thirds | Every local record | Every third record, in marks | Source delayed by 3 and 6 two-record marks | Last comparison delayed by one extra receiver mark |
| --- | ---: | ---: | --- | --- |
| Any nonzero change | 8 | 3 | 5, 7 | 8 |
| 0.001 | 18 | 6 | 8, 10 | 11 |
| 0.1 | 40 | 16 | 18, 20 | No crossing within 20 marks |

The first nonzero change is +1/4782969 third. Sampling every third
record misses the first crossing of 0.1 until count 48. For a
constant booking overhead and matched local origins across copies,
a delay by three marks at the source adds two at reception.
The third comparison tests the same slope, and a lag at the last
booking breaks it. The Collider [relay replay](relay.mjs) executes
both arms at every selected delay and checks equality to each
translated trace before compression. The three-release comparison
uses the [affine cross-product test](../../../../../../Lean/Time/ClockComparison.lean#L168)
on differences. The translation itself follows from the stationary
update. A constant common delay and a shift of clock origin stay
indistinguishable. This does not establish physical synchronization
or the [observer-clock certificate](../../../../../../paper/tex_fragments/OBSERVERS_TECHNICAL_SUPPLEMENT_PORT.tex#L31),
which also needs history, implementation and registry hypotheses.

## Reuse and scope

OW-04 can test the timing of a released radiative signal with this
instrument. OW-14 and OW-23 can use it to check whether a changing
response follows the chosen exposure. The relay is booked. Neither a
free massive trajectory, a rest-energy standard, a proper distance nor
a scale-dependent charge follows. A complete sphere can reconnect
these two channels. No conclusion about all apertures or change of row
grade follows from the restricted one.

[Derivation and assumptions](METHOD.md) · [Field clocks](../../../CLOCKS.md)

## Replay

From the repository root run Python 3.12 or later without optimization.
The first three checks use only the standard library and the two
committed receipts. The last two require NumPy, NetworkX, Node and
a sibling Collider checkout. Acquisition also uses the mounted run.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.experiments.two_line_delay
python3 -B -m "$m.read"
python3 -B -m "$m.check"
python3 -B -m unittest "$m.test_delay"
python3 -B -m "$m.acquire"
python3 -B -m "$m.controls"
```
