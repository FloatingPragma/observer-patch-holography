# How much of the rest price can the turn pulse recover alone?

**The two readers resolve a symmetric gap between
.0277772 and .0277784 radians per matched count.**
The input to the inverse consists of three charge
strengths on each of two releases. It receives no
stationary price, store comparison, momentum or target
ratio. The result requires matched timing across the
paths and the same transfer on both releases.

[Plan](CUBIC_PLAN.md) · [Pulse and reader](cubic.py) ·
[Tests](test_cubic.py) · [Scalar identity](ElectricTurn.lean) ·
[Homes, preparation and replay environment](README.md)

## 2a · What the charge detector measures

Keep the same two optical and signed reconstructions.
Use the designated direction (−2,1,2)/3 and repeat
along X. Give the same opposite [position phases](SPATIAL.md)
of gradient 1/4 to the two paths. Start at the constant
B input S. Ask for the same odd A output T at the
difference port. Combine integer stops coherently before
reading the total charge. Every other port counts as a
miss. Use one mobile lower on the otherwise vacant
calibration bank. At the same bookings repeat with
a neutral mark and the same positional actuator.

Let L(H) denote the two by two transfer obtained by
inserting matrix H between the position phases and
taking the indicated path difference. It is linear in H.
For each preparation measure the strengths of

    A = L(h),     A+C,     A−C,     C = L(h³).

These transfers have equal singular values by the
[opposite-copy argument](SPATIAL.md) with the common
phase for odd powers removed. Use s²(M) = Tr(M†M)/2.
For each preparation recover

    r = [s²(A+C)−s²(A−C)] / [4s²(A)].

With opposite diagonal prices ±m the B to A block of h
is Q†. The same block of h³ is Q†QQ† + m²Q†. Therefore
the charged and neutral linear responses coincide. Their
cubic responses differ by m²A. Polarizing the strengths
gives **r(charged) − r(neutral) = m²**. The implication
holds at finite gradient, including reflections. It
requires nonzero A and the specified common Q. No
approximation to a continuum derivative enters it.

On the filled comparison the same matrix h governs
the [occupied lift](../TURNS.md). For an occupied
eigenbasis the energy of an addition is its eigenvalue
above the filled sum. Since Q and Q† kill the two
constant columns and h² is at least m²I, |m| is the
lowest addition energy in the centred convention. The
voltage pulse and occupied return act on those same
columns. The empty calibration does not by itself
establish the occupied lift, the sign of the addition
or its price relative to the store. The [six-count
clock](READOUT.md) tests that last identification.

## How are powers measured by waits?

The spectral range is within ±1.2 radians per count
on both arms. Use the [angle expansions](../MOTION.md)
with x = sin²(θ/2). Write θ/sin θ = Σ bⱼ xʲ and
θ² = Σ aⱼ xʲ. Then bⱼ = (j+1)aⱼ₊₁/4 ≤ 1 and
a₀ = 0, aⱼ ≤ 4. For θ³ multiply the two series and
restore sin θ. The product coefficient at j is at most
4j. Retain degrees 0 through 29. With x at its maximum
the first tail is at most x³⁰/(1−x) and the cubic tail
at most 4(30+x/(1−x)) times the first. These are below
1.88 × 10⁻¹⁵ and 2.29 × 10⁻¹³ respectively.

Expand in harmonics sin(jθ) for j from 1 to 30.
Between B and A the cosine block vanishes by even
parity. Thus a forward count sequence of length j
gives the sine transfer up to the common factor −i.
For weights wⱼ use the [path splitter](SPATIAL.md)
with coefficients wⱼ/Σ|w|. Restore this known factor
after reading the charge. The three factors are about
3.995, 29.198 and 21.208. Each pass has 30 matched
free-count slots. Park shorter paths for the remaining
slots with the active generator off. Reverse by the
rail and copy switch and inverse phases. Keep the
common price, including any price of parking, matched
for all slots and paths. Control operations require
their own matched bookings. This protocol supplies
coherent routing and waits. It does not derive them
from the archive.

For audit the numerical replay uses Chebyshev moments
through degree 120 to evaluate each integer propagator.
For the odd harmonic of order l the plane-wave expansion
has coefficient 2(−1)^((l−1)/2) J_l(j·1.2). The absolute
Bessel series bounds |J_l(2z)| by zˡ exp(z²/(l+1))/l!
for nonnegative z. At z ≤ 18 the remaining sum from
121 is below 4 × 10⁻⁴⁸ by geometric comparison.
The replay keeps a separate numerical allowance of
10⁻¹¹ on normalized amplitudes. Direct powers on the
full array check the intervals. A smaller test compares
all 30 propagators to dense exponentials. Floating point
roundoff is covered by numerical checks without an
interval proof of the linear algebra.

## Which angle branch does the receiver read?

With normalized strength s use the [two reflections](SPATIAL.md).
A train of n odd passes gives probability sin²(nα),
α = arcsin s. Start with one. Invert the count interval on
the first increasing branch. Pick the next odd number
using only the previous upper bound, keeping nα below
1.15. Stop once the lower phase bound exceeds .55.
Otherwise fail after six readings or loss of progress.
Propagate the amplitude allowance and harmonic tails
after rescaling. Square the positive endpoints, subtract
and divide by the positive denominator interval using
both signs of the numerator. The short comparison alone
resolves the gap at each home.

A longer comparison uses a fresh stream. From the
short interval choose a period l and an odd length N
near 2000n with the midpoint near lπ+π/4. Verify
that the **entire** short interval maps into
lπ+[.25,1.25] before reading. Invert the new interval
on that branch. Reject disjoint intervals. Preserve
both results. The longest simulated comparison takes
3963637 passes. The probability calculation assumes
identical coherent operations throughout. A cumulative
drift is outside these allowances.

| Reading in radians per matched count | Short | Longer |
| --- | ---: | ---: |
| Observer 0, reserved | .0275290 to .0280166 | .02777722 to .02777832 |
| Home 1597151106, reserved | .0275384 to .0280258 | .02777723 to .02777833 |
| Observer 0, X | .0275420 to .0280390 | .02777720 to .02777838 |
| Home 1597151106, X | .0275454 to .0280423 | .02777720 to .02777838 |

Both homes use seed 2026120202, their own address
and streams 5 and 6. At most seven readings for
each of 36 strengths give combined risk at most
.0252 with .0001 per frequency. This uses fresh
2³⁸ simulated trials at each adaptive stop. The
count bounds assume the stipulated response laws and
matched controls. The replay used 132 readings in all.
Run `python -B -W error -m "$m.cubic"` with the same setup.

## Which alternatives survive?

Multiply every charged transfer by 3/4, preserving
directions, labels, delivery prices and all ports.
Keep the neutral transfer unchanged. The cubic response
ratio on that arm now equals m² plus (3/4)² times
the old neutral ratio. Subtracting the neutral ratio
gives about −.07605 on the reserved direction and
−.08162 along X. No nonnegative squared gap fits
the common-transfer reading. This control concerns
the interpretation of the pair of instruments.

An extra price u paid in every slot on all paths
cancels. If only active counts pay it, the cubic
block acquires 3u²Q†. The same charge records could
then imply an erroneous gap. The [drift test](test_cubic.py)
computes that change independently. The [v4 phase
study](../../../../../../openwave/rest_reference/reference_slip.md)
addresses its own guide and calibration.

The [archive coverage](../../../../../../openwave/rest_reference/clock_coverage.md)
of seven receivers at radius 13952 cannot supply these
new pulse records on the radius 3000 paired chart.
The [neutral pilot](../../../../../../openwave/rest_reference/neutral_pilot.md)
on eight holders also has a different clock. The
[lepton spacing exclusion](../../../../../../openwave/rest_reference/lepton_spacing.md)
prevents interpreting the six guide bands by a common
affine scale. No such assignment enters the present
measurement. A spinor charge with this gap still lacks
an independent species and physical scale calibration.
