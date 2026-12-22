# Do the three directions fit together from home to home?

**The direct interpretation fails in a flat three-dimensional
chart.** The five measured turns on a closed route through
homes 2, 5, 21, 62 and 24 require four dimensions if the
links are straight and have their echo lengths. The result
survives five percent changes of those lengths. An individual
ring also admits a curved description. Neither result proves
that pressure measures a spatial bearing.

This is Unison Anvil with [pressure exchange and release](THEORY.md)
on the Spindle hand. The example uses the three-channel
Level 1 pilot with seed 63192. Homes 0 and 79 receive the
same five reports. The [manifest](manifests.json) gives the
preparation digest. The final law remains open.

## 1 · Substrate

In the [same releases](README.md) enumerate every simple
five-cycle of contacts once. Use the addresses in the received
reports. Use no simulator coordinates or assumed surface shape.
Keep a cycle when each home identifies its instrument from
four [power and impulse comparisons](pressure.py). Use the
first resolved solution before capture. No later forecast
has to succeed or even be offered.

## 2a · Observer measurements and effective quantum fields

At each home read the cosine between the two channels that
serve the cycle. Use the challenge to one neighbor and the
second challenge with one extra wait to set the local mark
unit. Check both direct returns in the independent table of
addressed echoes. A direct return takes two units at each
end. The relative marks below come from different clocks.

| Home | Opening | Unit | Identification mark | Cosine interval rounded out |
| ---: | ---: | ---: | ---: | --- |
| 2 | 1077 | 2 | 1145 | −0.00059 to 0.00059 |
| 5 | 1013 | 2 | 1083 | −0.00102 to 0.00101 |
| 21 | 1020 | 2 | 1090 | −0.00077 to 0.00078 |
| 62 | 1071 | 2 | 1141 | −0.00008 to 0.00008 |
| 24 | 1018 | 3 | 1102 | −0.00780 to 0.00791 |

A more distant return along two contacts gives four units.
If half of every return were shortest distance at unit speed,
the two legs would have to be collinear with opposite outward
bearings. The measured cosines exclude this. In the following
test the longer returns need only follow the relay route.

## 2b · Emergent consensus universe

### Do the direct returns and pressures give a Euclidean chart?

Assume the five homes can be represented by fixed positions
in one Euclidean chart over the comparisons. Take each pressure
angle as the angle between the two straight segments meeting
there. First take each segment length to be one. The law of
cosines fixes all remaining squared distances to 2−2cᵢ with
cᵢ the cosine at the intervening home.

Let D contain the squared distances and J subtract the mean.
For any Euclidean realization, −J D J / 2 is the Gram matrix
of its centered positions. This follows by expanding each
squared difference. With a common cosine c the first row
of D is (0,1,2−2c,2−2c,1) and the other rows are cyclic shifts.
On the four nonconstant Fourier modes the Gram eigenvalues are

    −cos(2πk/5) − (2−2c) cos(4πk/5),     k = 1,2,3,4.

At c = 0 the smallest is (3−√5)/4, above 0.19.
If all cosines are within 0.02 of zero, each row of D
changes by at most 0.08 in absolute sum. Centering is
a contraction. The Gram eigenvalues therefore change
by at most 0.04. Four independent coordinates remain
necessary. At the planar control c = −1/2 the smallest
eigenvalue is below −0.11. A shift of at most 0.04 leaves
it negative, ruling out a Euclidean realization in any
dimension.

### Could small changes of the five rulers fix this?

For a separate argument let eᵢ be the directed edges around
the ring. Let their lengths lie anywhere in [0.95,1.05]
and keep |cᵢ| < 0.02. Write bᵢ = eᵢ·eᵢ₊₁ and aᵢ = eᵢ·eᵢ₊₂.
Indices wrap around the ring. Then |bᵢ| ≤ 0.02205.
Closure makes each row sum of the edge Gram matrix zero.

    aᵢ + aᵢ₋₂ = −dᵢ,     dᵢ = ‖eᵢ‖² + bᵢ + bᵢ₋₁.

Each dᵢ lies in [0.8584,1.1466]. Alternating the five
equations around the cycle gives twice each aᵢ as two
positive d terms minus three d terms. Thus aᵢ ≤ −0.141.
For any real coefficients tᵢ the Gram form is

    −Σ bᵢ (tᵢ−tᵢ₊₁)² − Σ aᵢ (tᵢ−tᵢ₊₂)².

The first sum of squared differences without weights is
at most four times the second. Reach a neighbor in two
backward steps of size two and use (x+y)² ≤ 2(x²+y²).
Since 0.141 > 4 × 0.02205, only constant coefficients
give zero. This again requires rank four.

For the planar control a different obstruction works for
**all positive lengths**. The turn from one directed edge
to the next has cosine above 0.48. Each turn is smaller
than 2π/5. But any closed polygon has total turn at least
2π. To see it, project onto a uniformly chosen direction.
Except for a set of measure zero, closure requires both
signs and at least two sign changes. For each pair the
chance of a sign change is its turn divided by π, by
uniform azimuth in its plane. Summing proves the bound.

### What else could give the readings?

A regular ring gives an explicit alternative whenever
each interval includes the reference cosine c. Write
φ = (1+√5)/2 and w = φ²/(1−c)−1. For c = 0 this
is greater than one. Use the unit hyperboloid with
inner product of signs (+,−,−). For c = −1/2 it lies
between zero and one. Use the unit sphere with its
usual inner product. Put five points at azimuths
2πk/5 with radius r in the last two coordinates, where

    r² = |1−w| / (1−cos(2π/5)).

Their first coordinates are √(1+r²) on the hyperboloid
and √(1−r²) on the sphere. Neighboring points have inner
product w. Set one unit of distance to the corresponding
geodesic length, arcosh(w) or arccos(w) respectively.
Second neighbors have inner product 1+(w−1)φ² since
(1−cos(4π/5))/(1−cos(2π/5)) = φ². Project the two
neighbors off the central point and normalize. Their
tangent cosine is

    (1+(w−1)φ²−w²)/(1−w²) = c.

This construction fits only one ring at a time. The
two-step return still follows the relay route. The
same data also admit internal pressure channels with
no spatial meaning. The test establishes neither a
common curved space nor gravity. A spatial reading
would need independent trajectories and a comparison
of frames beyond the normal component on each link.
