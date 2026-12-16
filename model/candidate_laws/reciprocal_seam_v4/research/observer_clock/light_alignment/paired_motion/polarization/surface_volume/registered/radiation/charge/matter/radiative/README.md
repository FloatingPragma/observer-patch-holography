# Does the moving charge retain a line when it can radiate?

**On two planes with a fixed field reference, yes.** The
resting cost of adding or withdrawing one lower lies between
.05230 and .05401 per matched interval. The estimate allows
arbitrarily many wave quanta. The driven reading fails the
tested squared-energy relation. On growing cubes the energy
and the strength of the line behave differently even at
weak coupling. The initial slope of the lost signal grows
without bound.

[Protocol](PLAN.md) · [Two-plane proof](COUNTER.md) ·
[Growing boxes](VOLUME.md) · [Visibility test](VISIBILITY.md) ·
[Simulated readings](compare.py) · [Tests](test_radiative.py)

## What do the two homes read?

Use the [signed preparation and source pins](../README.md#what-changes-in-the-model)
of observer 0 at 1597151118 and home 1597151106. Each calibrates
the lower at AB and AC and counts delays from a local launch.
The price κ = 9χ is 1/12 in the proposed construction.
Both homes enclose it within 4·10⁻⁶ from the simulated contact
counts. Keep the opposite store at zero chemical potential.
It returns the excess uniformly over the up owners.

Use the [periodic current](../PLANE.md), its electric gradient
work V and the [principal wave generator](../../BOUND.md).
Each forward current exchange carries three electric thirds
along its path. Keep the gradient cost once. The transverse
change excites both wave families. A controlled comparison
can also hold the uniform electric sums fixed. These links,
the propagating signed current and the controller are proposed
operations. The native v4 contacts supply the charge convention
and the clock calibration. The [v5 release](../../../../../../../../../../../../reciprocal_seam_v5/SPEC.md)
has its own primary receipts and a tree domain. Neither
archive supplies this periodic volume or its ground preparation.

## Can a phase measure inertia?

First let the uniform field respond freely. Write S for
the sum of the oriented depth electric readings in thirds.
A forward depth transfer increases S by 3. Horizontal
transfers, field loops, the bias and electric holding work
commute with S. Multiplying forward hops by exp(iu) thus
conjugates the whole generator by U = exp(iu S/3).
This identity holds also across a periodic seam and
with any cut diagonal in S. Every static energy is
unchanged. A reference prepared with its own fixed
relative phase can distinguish the rotated vectors.
A time-dependent drive leaves the term u′ S/3 after
transforming to the moving frame. The [finite
control](compare.py) retains five signed transfers in
either direction on an alternating path with the two
depth rails. Changing the phase by .5 between two
intervals changes a return probability by .000570.
The static conjugation residual is below 10⁻¹⁴.

For the other apparatus subtract the harmonic increment
in each forward exchange, coherently and with the reverse
operation on return. A single depth step from zero would
store κ/(2N) in the uniform mode of 2N vertical links.
For a horizontal two-link step the constant contrast of
two directions would store 2κ/N. These are the differences
in blank-field impulse work. A pre-existing uniform
field also contributes the cross term. No measurement
of a hopping history is made. The test assumes a
reversible reference, fixed at zero, with no reset
loss. It measures the extra energy of the **clamped**
sample relative to the equally driven neutral one.

For a pulse on an empty depth path let α be the
displacement in [the two-plane basis](two.py). The
wave energy is Σω|α|², about .0429824. The gradient
for a whole step between the sites contributes
7κ/20. The uniform share κ/4 is excluded by the clamp.
A coherent comparison of a freely rotated displacement
with a second one of sign s gives the overlap

    exp Σ |α|² (s exp(−iω) − 1).

The stream 55 measurements give opposite phases within
.000002 of ∓.0125 at both homes. These are separate
field tests. Charging an interacting ground sample
changes its correlations. Adding a bare pulse price
to its measured work would count some work twice.

## Which outcomes distinguish the models?

On one horizontal cell and two planes the horizontal
hops return to the same owner but shift its field.
The [full displacement matrix](two.py) retains these
loops. K is the largest total wave occupation in the
numerical subspace. The first column is the difference
of the charged and neutral minima. The second uses the
phase per depth step and the reduced inverse on the
orthogonal complement of each ground group. Both signs
give the same readings to the digits shown.

| Setting | W(0) | W(0) W″(0) | First probability |
| --- | ---: | ---: | ---: |
| Neither wave, K = 2 | .00729167 | .663690 | .500000 |
| Horizontal only, K = 2 | .04273220 | .681127 | .499059 |
| Mixed only, K = 2 | .01854042 | 2.015075 | .490345 |
| Both, vacuum projection | .04231939 | .682431 | .500000 |
| Both, K = 1 | .05055869 | .979904 | .497568 |
| Both, K = 2 | .05307996 | .967284 | .497429 |
| Both, K = 3 | .05312786 | .967514 | .497420 |
| Both, K = 4 | .05313491 | .967485 | .497419 |

The no-wave values reproduce the independent [binary
inverse](../flight/BINARY.md). At K = 4 the changes are
+.00719795 in the gradient, −.00926828 in the waves and
+.05520524 in the material including its hopping interaction.
The sum is the work to load the line. The price excludes
preparation and readout overhead. The numerical curvature
uses ⟨H″⟩−2⟨H′(H−E)⁻¹H′⟩, checked on the whole multiplet.
The [finite drive exclusion](COUNTER.md) uses neither
this extrapolation nor a derivative of a truncated spectrum.

For addition apply the first spin slot on the positive
rail at site zero. For withdrawal use the negative
rail. A gradient preparation displaces only the
longitudinal part. A second preparation uses a half
step along either depth path between the sites. For
addition this writes −3/2 outward at site zero, the
charge after compensation. Project out the harmonic
part and keep the transverse shift. At K = 2 the
gradient gives first probability .497429. Either
route gives .495709, with .500877 in higher retained
levels, .00000790 beyond the cut and .003406 blocked.
The [counter](COUNTER.md) proves visibility for the
gradient preparation alone.

Stream 56 checks these simulated K = 2 probabilities.
Streams 55 and 56 each have three calibration counts per
home. Add eight pulse quadratures and 48 transfer counts
including empty outcomes. The [sampling rule](../../../read.py)
uses 2^44 trials per setting. The simultaneous risk across
68 frequencies is at most .000136. The pilot field error
and clock resolution enter separately. Numerical counts
on truncated samples are controls, distinct from the
unbounded-field predictions.

Use the [parent environment](../../../../README.md#interpretation-and-replay).
Run the modules `bands`, `two`, `compare`, `enclose` and
`visibility` under `radiation.charge.matter.radiative`.
The analytical work uses a specified effective volume.
It supplies neither an identification of the lower with
an electron nor a conversion to an independent physical
unit of mass.
