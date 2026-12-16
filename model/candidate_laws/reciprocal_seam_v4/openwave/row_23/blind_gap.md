# Which frequency did the two holders record?

**2a · Four rates on two launch fields select one common exchange angle
even allowing 32 turns of the gap per material write.** The two settings
also give the electric coefficient without an absolute starting flux.
The resulting prediction for the corrected BC return work requires a
common price unit.

[Decoder](blind_gap.py) · [Frequencies](blind_gap.json) ·
[Independent interval checks](test_blind_gap.py) · [Field copies](pulse_gap.md)

Use the B and C follow-ups in the linked comparison at Level 202, r3000,
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
B (1597177784) holds the lower single and C (1597177736) the neutral upper.
Keep the balanced exterior, park the faces, isolate BC. Use one copy
of the prescribed circulation to lower the BC field by one third-unit.
Reserve the three-copy change for a check. These are simulated rates
from the specified starts. The **decoder** receives only the first two
pairs of rates, the relative field settings and the frequency bound.

## A held hop

After one unbooked visit, C asks whether it holds the lower single
(rate p). On fresh copies B and C jointly read the odd exchange sign
including the electric write (rate o). Assume the [two-order
generator](../../SPEC.md) up to a scalar, with diagonal entries −d,d and
off-diagonal −g for a common unknown g > 0. Set w² = g²+d². The
[contact identities](guide_price.md) give

    r = (1/2 − o)/p = d/g,       sin² w = p(1+r²).

At a second visit on unmonitored copies the hop rate must therefore be

    p₂ = 4p cos² w = 1 − (2p−1)² − (1−2o)².

| Relative cut in thirds | p | o | Predicted and simulated p₂ |
|---:|---:|---:|---:|
| 0 | .49969808 | .47349019 | .99718856 |
| −1 | .49996645 | .49115865 | .99968732 |
| −3 | .49969808 | .52650981 | .99718856 |

Even all integer hop rates miss the reversed detuning on the last row.

## Resolve the turns before comparing work

Let α = asin √(p(1+r²)). For each row form candidates
g = (nπ ± α)/√(1+r²) with 0 < w < 32π. Of the 64 × 64 pairs for
the first two rows only (+α₀,+α₁) gives the same g. The next mismatch
exceeds .00392. This gives g = .78539816 and d₀,d₁ = .04166667,.01388889
in radians per material write. Allowing a different g on each row
restores the alternatives π−α, indistinguishable at every integer stop
by both of these readings.

The full exchange changes BC by +3. For an electric price χ times
squared flux this gives d = χ(6E+9)/2. Thus χ = (d₀−d₁)/3 = 1/108
in this trial. Extrapolating d₃ = 3d₁−2d₀ predicts **both** held
one-visit rates. The [difference field](../row_26/return_work.md) of a
booked exchange and inverse separated by one field write has corrected
price 9χ/6 = (d₀−d₁)/2 = 1/72 if the field and contact units agree.
The field calculation uses its own declared χ. Numerical agreement
checks consistency. It supplies no independent conversion between the
field and material clocks, switching-work balance, or rest price.

**Precision.** With errors up to .0001 per one-visit rate, any other
compatible rates are within .0002 of the ideal ones. The 128-bit interval
check on those larger boxes separates every competing pair by more
than .003. The recovered g and χ errors are below .00026 and .00024,
respectively, and the corrected-work forecast error below .00036.
The two-visit prediction moves by less than .00005 before its own
measurement error. These are required resolutions. No sampling claim
is made.

## Change the stocks and predict a return

Use the same g, χ on the [one-positive release](../row_04/rail_tag.md).
One colour starts at G or J with the exterior fixed at G. Moving one
edge changes the squared flux sum by one, so |d| = χ/2. The BC rates
predict hop probability .49999627. Each leaf has one contact per sweep
and a hop cannot return within that sweep. Both five-write releases
reproduce this probability of absence from their respective launch leaf.

On the coefficient intervals above, the hop rate increases with g
(both g²/w² and sin² w increase) and decreases with |d| (sin w/w
decreases). The worst corner gives p > .499736. By the linked overlap
proof the two probabilities of absence from any one holder at unmarked
ages t and t+5 therefore sum to **more than .29270**. This transfers
the calibration conditional on common coefficients, the isolated tree
and its repeating schedule. Colour preservation uses the separate
tag symmetry. No field-clock conversion enters.

## Why exact rates are stronger than finite ones

For these **exact v4 predictions**, one can even remove the turn bound.
This proof uses the generating parameters. Any other common exchange
rate rescales both wᵢ by the same positive λ since rᵢ are fixed. Thus
λ = σᵢ + nᵢπ/wᵢ with σᵢ = ±1. Put Dᵢ(x) = x²/16 + dᵢ², using the
actual d₀ = 1/24 and d₁ = 1/72. Squaring twice shows that π is a root of

    [(σ₀−σ₁)²D₀D₁ − x²(n₀²D₁+n₁²D₀)]² − 4x⁴n₀²n₁²D₀D₁.

This rational polynomial must vanish identically by transcendence of π.
The constant term forces equal signs. What remains is
x⁴(n₀²D₁−n₁²D₀)², forcing both integers zero since the squared
detunings differ. Hence λ = 1. At finite precision arbitrary large
common rescalings can return arbitrarily close at finitely many
integer stops. Partition the torus of phases modulo π into small boxes
and take differences of integer multiples in the same box. Adding
such a difference to the original phases preserves rᵢ and approximates
the original readings. A finite resolution result needs a scale restriction.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.blind_gap`.
