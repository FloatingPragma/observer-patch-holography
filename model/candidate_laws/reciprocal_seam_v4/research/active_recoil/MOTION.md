# How can the middle receiver weigh the addition?

## What a phase impulse measures

Use the [active reference](ADMISSION.md). Change the bridge
strength to sg and give the far bank a phase θ. Apply the same
two interventions to the blank. The uniform input has opposed
weight sin²(θ/2). On one outer line r the opposed and middle
block squares to E²I, where E² = r² + 2s²g². Its off-diagonal
propagator therefore has amplitude −i√2 sg sin(Et)/E. The
middle excess at receiver count t is

    y(t) = sin²(θ/2) · 2s²g² sin²(Et) / E².

Taking the difference removes the entire blank because the
same one-body motion acts on the occupied columns and the
addition. This uses the [ordered many-stock terms](../port_crossings/TREE.md).
It does not require the blank to be motionless. The [pulse
account](kick.py) retains its work. Reversal at full gain
costs the blank about 21.35078 phase units. The added column
has zero bridge mean before and after each kick, so the excess
mean work of the kick is zero. The oscillation measures
interference between two lines. It gives no measurement of a
free particle's kinetic energy.

Pool all 24 middle seats. Distinct eigenvectors of M enter
orthogonally in this sum. The small admixture outside the
lowest plane hence changes the probability by at most its
weight. The detector uses no spectral projection.

## Read the frequency from counts

The middle observer samples one uniform seat, once per copy.
Multiply the loaded minus blank rate by 24. For θ = π the
excess is a constant times 1−cos(2Et). Use counts 0,1,2
and consecutive triples centred at powers of four up to
4¹². The [angle reader](../native_pairs/frequency.py)
applies to the negative excess. It brackets cos(2E) using the
first two departures from the initial value. The next three
values a,b,d around t give the direction of

    (2b−a−d, (a−d)tan E).

The factor is positive for the negative excess. Use its
angular interval to refine the phase, rejecting ambiguous
windings. The initial hypothesis 0 < E < π/2 follows from
m < g, s ≤ 1 and g = π/4. The gain value sets the domain
of the construction. It does not enter the count inversion.

At one eighth the initial ratio is unresolved. Retain the
failed result and use the registered doubled spacing only
if y(1) is positive and y(2) > 2y(1) throughout the count
intervals. Since y(2)/y(1) = 4cos² E, this establishes
E < π/4. Otherwise E and π/2−E would give identical
oscillatory shapes on the even visits. Divide the recovered
angle by two. This branch assumes matched exposures through
count 33,554,434.

Let a and b denote the full and half strength frequencies.
The [inversion](reader.py) is

    m² = (4b²−a²)/3,        g² = 2(a²−b²)/3.

Take the positive roots only when both squares are resolved.
Propagate opposite interval endpoints. For three fifths
strength the predicted frequency c satisfies
75c² = 11a² + 64b². [Lean](Reading.lean) checks these
identities. For the third-turn forecast use sin²(θ/2) = 3/4.
Vary sin²(ct) by at most t times the frequency half-width
and bound the prefactor at the endpoint gains and frequencies.

Moving the middle bias at setting one from port three to port
two changes the tip increment from −9/108 to −15/108. The
[balanced branch](../balanced_tip/contact.py) is identical
on both replicas apart from the intervention. The common
outer line and its admission survive. The two diagonal
blocks of the opposed comparison cease to be negatives of
each other. This gives the failed third-turn prediction.

## Independent readers

For the [work measurement](meters.py) use ten comparisons.
At each contact choose a home uniformly among twelve and a
neighbouring tip uniformly among five. Read the negative
exchange mode at an outer bank and the positive mode in the
middle. The corresponding occupation rates carry weights
24g, −24g, 24g. A separate uniform tip reading on each bank
has weight ±108z for the calibrated squared field price z.
For each bridge choose one of 24 matched pairs. Measure its
sum and difference occupations on separate copies, including
the relative seat sign. Their weights are 24g and −24g.
Subtract the occupied blank on all ten comparisons. The
[operator check](test_bank.py) reconstructs the complete
72-seat matrix. Normalizing the contact comparisons by 24
instead of twelve loses half that contribution.

An [exterior colour](../port_motion/exterior.py) probes
a random outer bearing with its two seats. Keep both
occupations, including doubles. Multiply the inferred
mean response by 24. Divide by the occupation excess
measured on a separate random outer seat after scaling by
48. Reject any interval containing zero in the denominator.

## Resolution

Use 2³² independent synthetic trials per marginal and
conditional preparation. For fewer than 4096 marginals
allow ε = √(log(8192/.01)/(2·2³²)) + 10⁻⁸ at family risk
.01. The middle excess radius is 48ε + 10⁻⁶. The extra
allowance covers the small unwanted weight and numerical
error. The [independent long exposure check](test_bank.py)
compares both lower columns with the analytical response
through the largest offset. This is a floating-point
comparison. There is no interval arithmetic certificate.

For work, evaluate all corners of the gain and field
calibration box and allow 2ε times the sum of absolute
weights. Keep the separate [donor and exterior slope
bounds](../port_motion/HANDOVER.md), including the colour
reference and gain calibration. Risks across these separate
families add. The trials give simulated resolution under
the declared stable clock. No laboratory throughput is
assumed.
