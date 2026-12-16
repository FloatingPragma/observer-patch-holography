# Can two independently loaded charges test the sign in free motion?

## Choice of comparison

Use the three-axis setting (X−2Y+2Z)/80 on the
[tracked charge](PLAN.md) and its full positive band.
Prepare the lowest B column aligned with the positive Y
tag at rest. In the decoded positive basis form two inputs
by separately retaining reports with x > 0 and x ≤ 0,
then normalizing each. Count both copies and both tags.

Release each alone, their equal superposition at phases
one and i, and both together, with the same filled reference.
Use all the same bookings in the two-charge release. Predict
the probability of finding one charge in each half from
only the single-addition counts. Keep both same-side outcomes.
Test a retained source label and the opposite sign. Use the
23 and 46 count stops. A prediction compatible with unchanged
source labels does not resolve exchange.

Include the work to make both initial columns, the change in
the entire filled reference when setting the path phases and
the cost of changing from the resting to the moving addition.
Assess the action of the two perpendicular half turns on the
moving modes, including the change of setting during a turn.

## What survives when the charges fly freely?

The [source selection](https://github.com/FloatingPragma/observer-patch-holography/commit/f76cc0656515df583c68d7661ca1c92a3bb3db88)
fixes the two regions and stops. Each [home](README.md) can
ask which side of the centre a decoded added charge reaches.
Decoding uses the polar positive-band
[encoder](../MOTION.md#which-packet-and-reference) including
the twisted transfers. The two sources are orthogonal because
their decoded supports are disjoint. They have moving-mode
weights .303721 and .696279, respectively, against the
uncut wave. Each also includes higher frequencies. The
pair experiment does not put two additions in a single mode.

Call the released columns a and b. Let P collect the positive
X outputs. On independent launches measure x = a†Pa, y = b†Pb.
The single-charge superpositions give (x+y)/2 + Re z and
(x+y)/2 − Im z, with z = a†Pb. With the occupied action
of the [paid paths](../paid_path/PATH.md), the probability
that both appear at positive X is the determinant of their
projected Gram matrix, xy−|z|². The other side gives
(1−x)(1−y)−|z|² since a†b = 0. Hence

    P(split) = x+y−2xy + 2|z|².

The retained-label control drops the last term. An opposite
exchange control gives its negative. For the latter, sum
the symmetric amplitudes including common seats with their
normalized weights. It changes the occupation rule. The
retained-label comparison uses two distinguishable banks
with the same individual routes.

| One charge on each side | Single-input prediction | Observer 0 | Home 1597151106 | With labels | Opposite sign |
| --- | ---: | ---: | ---: | ---: | ---: |
| 23 counts | .962961 | .962961 | .962960 | .960220 | .957479 |
| 46 counts | .930806 | .930806 | .930805 | .923019 | .915232 |

The prediction column and controls use observer 0. Retain all
three joint outcomes. With [count radius](READINGS.md#precision-of-the-comparison)
ε the complex overlap error is at most d = 2√2 ε.
The two partial derivatives of x+y−2xy have magnitude at most
one on the probability square. The final split comparison
therefore has radius 3ε+2d(2|z measured|+d), below .000016
at both stops and both homes.

## Do the visits give that sign without a sign command?

The [occupied simulation](visits.py) starts at seats zero
and one on 1196 ordered additional modes. The filled
negative modes stay in their own bank. Use the same order
for loading and reading. For each adjacent contact the
[payment rule](../paid_path/path.py) fixes the reciprocal
field and reserve from the occupied word. On a two-lower
cut the maximum required combined credit is nine.
All 714610 unordered pairs are represented. The simulation
uses the local blocks of the paid visit, storing each pair
symmetrically. A spectator sees the one-occupation block
on the active seats. A pair on the active seats follows the
two-occupation block of the same four visits. No exchange
sign enters the propagation.

For Q = U Σ V† prepare the two input columns in the U basis.
Eliminate them by adjacent rotations and phases and reverse
the elimination to load them. During free motion the two
occupied forks each acquire the phase of their own full
minus ground price. No path mixing acts during that wait.
For readout take an orthonormal basis of the span of both
columns at both named stops. Compress these four columns
to the first seats, then expand to their U images. One
decoder works across both stops and their coherent mixtures.
Its completion on the unused columns is a design choice.
The 11937 adjacent rotations include loading and decoding.
The compilation uses the specified dynamics and stops.
The decoder is tailored to that domain.

The [independent calculation](flight.py) instead evolves
the dressed physical rail columns with the sparse generator,
undoes the band projection and sums the squared two-column
minors. The three rates agree within 10⁻¹⁰. On six seats
the [full configuration check](test_paths.py) also compares
every input and output to direct visits including the fields,
then reverses them. Six visits in place of four can preserve
the single matrix and change occupied probabilities. The
measurement tests the specified apparatus. It cannot infer
its occupation law from single-charge data alone.

## Which settings and charges turn together?

Use the [calibrated position pulses](../rotated_chart/README.md)
on fresh copies to realize the X and Y half turns. Turn the
counter k with the chart. Real signed steps rotate with the
reports, while reflections stay at zero phase. It follows
entry by entry that W_R h(k) = h(Rk) W_R. Check this equality
on both orders at every intermediate setting. Each turn
maps the occupied ground and the selected addition into the
corresponding bands at the same prices.

The two final settings coincide. Their one-body operations
differ by −I, so on N occupied columns the relative overlap
is (−1)ᴺ. The replay compares the two products on the actual
occupied columns by determinant. Both homes see full order
difference on the hole and on the moving addition, and zero
on the filled reference. The per-turn error bound from the
pulses is below 2.5 × 10⁻¹⁰. Allow four such errors in a
comparison. This concerns the discrete chart operations
and their common controls.

## Work of the changed setting

Each singular mode has ground price −Eⱼ after the same
constant subtraction. The full-array difference for filling
the ground at k instead of zero is Σ(Eⱼ(0)−Eⱼ(k)).
For a sudden switch with the original occupied columns
held fixed, each negative column contributes

    −sⱼ(0) Re[uⱼ†(Q(k)−Q(0))vⱼ] / Eⱼ(0),

by taking its A and B components in the original singular
frames. The extra resting B column contributes zero at
the instant of that switch. A reversible change of occupied
basis then carries the initial columns to the requested
ones. Its mean work is the remaining energy difference.

| Mean phase cost | Filled | Filled plus one |
| --- | ---: | ---: |
| Switch of the transfer | .00505309 | .00505309 |
| Change of occupied basis | −.00876979 | −.00866351 |
| Total | −.00371670 | −.00361042 |

Subtracting those totals leaves .00010628, the change in
one measured charge price. The two cut packets separately
cost .03430540 and .03068509 above the filled ground.
Their sum exceeds two lowest additions by .00922237.
This accounts for mean work on the stated array, with
coherent reversible loading and no residual route record.
Construction and maintenance of the controller, registration
of its phases and the external sorting operations are
supplied. No laboratory efficiency is inferred.
