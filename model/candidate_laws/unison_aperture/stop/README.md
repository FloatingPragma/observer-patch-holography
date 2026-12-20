# Can a receiver stop and weigh the same charge?

**Yes, on Unison Aperture in the units of this candidate.**
On Level 2 seed 99193 with the Spindle hand, homes 282
and 285 encounter a negative charge. They brake it, hold
it for one whole local interval and release it. Homes 0
and 319 each recover all three measurements from their
deliveries. No packet number links them.

| When | Reading used | Permitted weight |
| --- | --- | ---: |
| Approaching | Motion, voltage and calibration beams | 0.432635 to 0.433392 |
| Braking | Field, transfer and time to balance | 0.433008 to 0.433014 |
| Held | Remaining energy | 0.4330124 to 0.4330136 |
| Held | Twice the clock advance | 0.433003 to 0.433021 |
| Receding | Motion, voltage and calibration beams | 0.432987 to 0.433040 |

The common value agrees with √3/4. The example is the
one aligned stop in the test with a resolved long
[mechanical inversion](../MEASURE.md) on both sides.
The hand and the choice of conversion set the scale.
This charge has no measured spin or exchange statistics.
Its weight gives no electron mass. The final law remains open.

## 1 · Substrate

[Unison Aperture](../README.md) creates both charges at a
strict repair. Use its retained overlap and the same
electric work rule. The [controller](law.py) supplies a
local turn and a latch. At the lower address, count local
marks from the first echo in units of the echo separation.
At count 5 modulo 8, look for one occupant away from both
ends by at least 0.0001 in share. Neither home may have
another occupied contact. Read the sign of the charge
at the lower home. Require a nonzero sign and an analyzer
vector of length at least 0.0001.

- **Aligned.** Rotate the measured vector onto the contact
  axis facing the opposing electric force. Use the sign
  of the voltage rounded to millionths. At zero voltage
  choose the forward direction.
- **Axial.** Only interchange the two arms if necessary.
  This can keep a transverse difference even at a stop.

If the powers first balance before reaching a home during
that service, switch off the coupling for the remainder.
Hold for the next service if the charge is still the sole
interior occupant at the required margin. Otherwise ordinary
service resumes. Keep the same clock running throughout.
The switch requires a local comparator. The model supplies
its action and does not price the controller. No extra
charge, target energy or clock rate enters this operation.

The two homes report the action and time to balance alongside
the ordinary [meters](../MEASURE.md). A clean capture
has just the braking and waiting pieces, followed by one
whole hold. Require a single occupant throughout, no change
of share or energy in the hold, zero longitudinal difference
and no voltage change due to the signal during the hold.
Count a missing or interrupted comparison separately.
The original settlement rule ends the experiment.

## 2a · Observer measurements and effective quantum fields

### What did the field take?

Orient the contact along the measured transfer of magnitude x.
Write G and H for the oriented voltages before and after the
braking exchange. The signed charge q obeys G−H = q x. Put
g = −q(G+H)/2. The field receives W = (H²−G²)/2 = g x.
Let B be the energy remaining at balance. Then the incident
energy was B+W. The [electric impulse](../THEORY.md)
reduces the longitudinal difference from g t to zero in
time t. The mean transfer identity gives

    x/t = g t/(2 B + W),     B = g (t²−x²)/(2 x).

This first weighing uses neither the energy meter nor the
clock of the charge. The [reader](read.py) checks it against
the held energy and against the incident energy less W.
At mark 1245 of home 282, the incoming charge has energy
0.486376. The field gains 0.053363 to 0.053364 by mark
1246. The charge stays held to mark 1247.

For the three analyzer readings P and invariant weight M,
the held energy obeys B² = M² + |P|² because the longitudinal
difference vanishes. The [clock](../THEORY.md) advances by
ω = M²/(2 B) in the hold. Thus twice the rate agrees with B
only at rest in all three components. Even at an axial stop,
√(2 ω B) should recover M. The phase convention and the
bound of a quarter radian per span come from this candidate.
Without the bound, whole extra turns would be unresolved.

### Can one hide the finer timer too?

Take the squared magnitude of the three differences before
the controller acts and subtract the squared magnitude at
the hold. Call the drop D. The controller's turn preserves
the first magnitude. The transverse pair stays fixed through
the braking exchange. Thus D = (g t)² = (B+W)²−B². This gives
a second balance from voltage and analyzer readings alone,

    t = √D/g,     B = (D−W²)/(2 W),     M² = B²−|P held|².

The two spans, capture and hold, give a separate clock
test. During the first, the moving part contributes
√(t²−x²) times the held rate. The rest contributes 1−t
times that rate. Their sum predicts the ratio of the two
observed advances without using the clock, the transfer
meter, either energy or the fine timer,

    ratio = 1 − (W/g)² / (t + √(D−W²)/g).

For the two adjacent flights the [reader](read.py) first
tries the mechanical inversion without the signal's own
analyzers. It also reports a shorter test with the preceding
analyzers. Rotate those by the pilot readings and take the
first piece at speed v and signed impulse I. Its opening
energy is (Pz + I (1−v²)/2)/v. Subtract the squared magnitude
of P from the squared energy to recover M². Stop following
a charge at the first ambiguous contact or inconsistent sign.

### How often is the comparison possible?

Use the pilot on Level 1 seed 63192 and Level 2 seed 97193.
On Spindle the seven resolved aligned stops in the pilot
give no clean outgoing weighing. Keep the same controller
for new Level 2 releases on seeds 99193, 100193 and 101193.
The first two give 216 and 50 readings per home. The last
settles after 46 with incomplete ranging. Keep its length
and make no weight estimate there.

The following counts cover the two complete test spheres.
Use |x| at least 0.0001 and a positive braking estimate
of width at most 0.02. Retain the failed attempts.

| Hand and setting | Attempts | Balance | Full hold | Clean | Resolved | Negative among resolved | Twice the clock agrees with energy and braking |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Spindle aligned | 1,137 | 17 | 17 | 14 | 14 | 5 | 14 |
| Spindle axial | 1,184 | 156 | 154 | 148 | 142 | 70 | 0 |
| Loom aligned | 1,171 | 20 | 18 | 14 | 14 | 8 | 14 |
| Loom axial | 1,188 | 159 | 155 | 145 | 137 | 69 | 0 |

All resolved balances show positive work into the field.
On aligned stops the common braking interval is 0.4330118
to 0.4330134 on Spindle and 0.4999980 to 0.5000011 on
Loom. The axial control leaves a transverse response at
every resolved stop. Its direct readings fail, yet the
combined estimate √(2 ω B) still admits √3/4 on Spindle
and 1/2 on Loom throughout.

The shorter inversion resolves both adjacent flights for
two of the fourteen aligned stops on Spindle and four of
fourteen on Loom. The longer inversion succeeds on both
sides once on Spindle and never on Loom. The short and
long comparisons all admit the corresponding weight.
These are selected encounters with repeated use of the
same releases.

The second balance without the fine timer resolves all
28 aligned stops and 98 of 142 and 99 of 137 axial stops
respectively. The ratio prediction agrees at every resolved
braking comparison. It distinguishes a slower first advance
from equality at all 28 aligned stops, at 86 axial stops
on Spindle and at 88 on Loom. For home 282 the predicted
ratio is 0.976267 to 0.976269. The clock gives 0.976228 to
0.976307. The timer omission, short inversions and extended
clock checks are additional analyses of these releases.

## 2b · Emergent consensus universe

### Can the same charge time its journey?

Use the clock advance at the aligned hold as one unit.
Match events by [unique occupancy and crossings](../MEASURE.md)
on the echo marks. Sum the principal increments on each
side of the arrest and divide by the measured advance in
the hold. There is no frequency or assumed weight in this
measurement.

An independent calculation uses the energy U and longitudinal
difference Pz reported at the end of each traveling span.
The transverse magnitude is constant across the pieces of
that span after the turn. Reversing the row order keeps
that magnitude. Thus the same B applies to each piece.
The clock rule predicts the reading in held units,

    B = √(U²−Pz²),
    elapsed = Σ (B held / B) √(piece duration²−transferred share²).

The unknown factor M²/2 cancels. Use whole marks on one
contact and the finer timer at a crossing. The last column
below drops the ratio of balanced energies. It tests timing
by transfer along the contact alone.

| Marks of home 282 | Clock in held units | From motion and powers | Transfer alone |
| --- | ---: | ---: | ---: |
| 1240 to 1245 | 4.377165 to 4.377534 | 4.377323 to 4.377358 | 4.752915 to 4.752920 |
| 1247 to 1254 | 6.898946 to 6.899492 | 6.899176 to 6.899228 | 6.935133 to 6.935138 |

The incoming path runs from the contact with 283 to the
one with 285. It returns to the contact with 283 after
release. On the aligned test panel the comparison agrees
on all 32 tracked spans on Spindle and 48 on Loom.
Transfer alone remains tied in six and nine respectively.

The three residual components at each aligned hold have
magnitude at most 0.000001501 each including meter error.
With held energy above 0.43, the factor M/B held differs
from one by less than 0.00000000004. Multiplying the
measured intervals by this factor gives the [proper
interval of this carrier](../THEORY.md). The calibration
checks that specific clock on identified portions of its
journey. The optical response, timing service and contact
geometry are supplied. An independent clock built from
different matter, free spatial ranging, gravity and a
conversion to seconds remain open.

## Replay

The [bookings](law.py) and [manifest digests](manifests.json)
cover both hands and both settings. Follow the [Aperture
replay](../README.md#replay) with a fresh output directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.unison_aperture.stop
python -B -W error -m "$p.law" "$output" "$collider"
python -B -W error -m "$p.read" "$output"
python -B -W error -m pytest -q model/candidate_laws/unison_aperture/stop
```

The reader writes `balance.json` in each panel. Use
`spindleL2-99193_aligned` and the contact [282, 285] to
locate the example. The intervals propagate rounding at
the meters. They are bounds within this calculation.
The [tests](test_stop.py) also change both reports of
the same time or phase to check that agreement between
the two homes cannot by itself pass the experiment.
