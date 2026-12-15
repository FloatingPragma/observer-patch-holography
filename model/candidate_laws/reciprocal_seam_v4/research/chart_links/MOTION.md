# Does the moving signal have a rest minimum?

## One detector choice per chart

C₀ through C₅ use a periodic row. Each slot names an oriented
fivefold port by acting with its chart on the first port.
Write S for the diagonal of signs that indicate the near
or far hemisphere of this port relative to the first.
Thirty entries have each sign. Right multiplication by
the chosen vertex leaves this port fixed. Two implementations
use different records. The [pitch calculation](travel.py)
takes the sign of a spatial axis dot product. The
[site calculation](sites.py) uses a comparison of the
three-dimensional colour projectors of the two ports.
The overlap trace is 1, .523607, .076393 or 0. A threshold
of 1/4 separates the two halves. These are calibrated menu
values, with the same signs at every threshold strictly
between .076394 and .523606. Using the weak projectors and
threshold 1/2 is a control.

If the circuit step P itself translates by this sign,
the moving price is obtained by replacing P in M by
P exp(−ipS). The two lowest prices at p = .1 are .245668
and .335010. The first is below the stationary cost. This
excludes identifying that cost as the minimum on the
variable-pitch continuation of this specific direct route.

## A transfer with a minimum

Retain the stationary comparisons. At each address use an
empty first rail and an occupied second rail. A lower
compares moving to the opposite rail at that receiver with
moving to it one receiver away in the recorded sense.
Give these two alternatives opposite signs and the same
exchange gain. In the periodic basis the declared rule is

    H(p) = [ M   D  ]    D = g(I−exp(−ipS)).
           [ D† −M  ]

The opposite sign of the second rail and the two transfer
amplitudes are design choices. Occupations use the
[controlled interchange](../turn_pairs/OCCUPATION.md).
The calculation assumes equal terminal prices for the
spatial routes. The separate [charged cable](WORK.md)
pays its full field change. The state preparation, holding
of exterior fields and spatial controller are supplied.

For a normalized eigenvector take the expectation of the
anticommutator with diag(I,−I). It gives 2E times a number
between −1 and 1, and also twice the mean of diag(M,M).
Consequently |E| ≥ m. Equality requires the input to lie
on one rail. D is invertible unless p is zero modulo 2π.
At zero the two lowest addition columns have price m.
There are sixty positive and sixty negative columns at every
pitch by continuity and the gap. Conjugation by the rail
matrix with entries 0,−i above and i,0 below gives −H(−p).
A vacancy at the opposite pitch has the corresponding
positive cost.

In the continuation near zero let V contain the two low
columns of M. Eliminating the opposite rail in the eigenvalue
equation gives M + D(E+M)⁻¹D† on the first rail. Since
D = igpS + O(p²), the second-order coefficient on the pair is

    g² V† S (m+M)⁻¹ S V.

There is no first-order matrix. The other first-rail columns
are separated by a gap, so their induced change enters at
higher order. Both inverse curvatures are .70599245 in
receiver units. The symmetric difference at .001 gives
.70599345 and .70599344. This continuation is a mathematical
check. The six receivers do not resolve arbitrarily small
pitch, and the coefficient has no calibration in metres.

## Infer both terms from motion

Start in the zero pattern, multiply successive receiver
amplitudes by alternating signs and undo after the wait.
At pitch π the transfer is 2gI. The prepared x therefore
gives a two-rail oscillation with β = 2g and E² = m²+β².
The first and second amplitude coefficients are

    a = cos(Et) − i(m/E) sin(Et),    b = −i(β/E) sin(Et).

On separate copies report z = |b|², r = |a+b|²/2 and
y = |a+ib|²/2. At count one the ratio ρ = (r−1/2)/z
gives m/β. With f = √(1+ρ²) the pair
(1−2zf², (2y−1)f) gives the cosine and sine of 2Et.
Enclose the measurement rectangle in its circumscribed
disk. Use its tangent angles and intersect windings at
1, 4, 16, 64 and 256 counts. Start with 0 < E < π,
which follows from m ≤ 2g and the booked range of g.
The reader rejects ambiguous intersections. Then
m = Eρ/f and g = E/(2f). The transfer and phase records
alone give g between .78509 and .78562 and m between
.297746 and .303126.

## Predict both senses at a different pitch

At p = ±2π/6 and count two predict transfer and the joint
probability of arrival on the second rail with positive iL₃,
where L₃ is the third perpendicular half turn. The
calculation uses the measured g interval from the
alternating experiment and the declared shape of H/g.
The operator norm of H/g is at most 8 by the three local
comparisons and the transfer norm. Integration of the
unitary difference therefore bounds the probability error
by 8t times the gain half-width plus preparation error.

The [independent site implementation](sites.py) builds all
720 columns using the link list and individual neighbour
moves. It never uses an inferred energy or gain. It sums
the six target flags. The alternate weak routing changes
the order of the two joint readings.

| Two counts | Predicted | Site replay | Simulated hits |
| --- | ---: | ---: | ---: |
| Forward transfer | .70596 to .71435 | .710135 | 1419545 |
| Reverse transfer | .70700 to .71539 | .711176 | 1421679 |
| Forward joint plus | .46154 to .46993 | .465717 | 930762 |
| Reverse joint plus | .31597 to .32436 | .320154 | 639736 |
| Weak routing forward joint plus | Control | .248021 | |
| Weak routing reverse joint plus | Control | .306587 | |

## Prepare and count the occupied guide

Begin with all 360 second seats full. Turn on the spatial
transfer D by a common factor 10a³−15a⁴+6a⁵ over 256
receiver counts. Use the midpoint fraction a of each of
512 half counts and include both endpoint switches. The
[finite replay](reference.py) evolves all occupied columns
and charges each change of generator to their expectation
before the switch. It uses half-count control. The mean
changes from −848.230016 to −963.198164 and 114.968147
returns to the controller. The expected number of positive
occupations is 1.015 × 10⁻⁸ and the excess energy is
2.803 × 10⁻⁸ rounded up. Holding each setting for a whole
count with the same duration gives .074997 positive
occupations and .511341 excess. These are numerical results
on the finite guide. No exact precision bound on the ramp
is assumed in the reading.

The zero pattern has D = 0 throughout. The initial filled
subspace there stays the entire second rail exactly. Each
kick permutes pitch blocks. After reversal a zero-pattern
measurement sees only the columns starting in that block.
Subtract the ordinary bank from one carrying the additional
first-rail column x. The measured difference of means is
exactly its contribution by linearity of the trace.
For columns Y and a one-body detector F the counting
polynomial is det(I+(z−1)Y†FY), by taking the determinant
of the overlaps weighted by z on each hit. Its eigenvalue
factors give independent Bernoulli counts for sampling
the total. The [counting derivation](../electric_frame/FILLING.md)
uses this same instrument with a larger address set.

At the two withheld pitches the ordinary joint plus mean
is 25.573945. The loaded means are 26.039663 and 25.894099.
The simulated differences are .466024 and .321227. The
whole ordinary impulse costs 81.545037 over both switches.
Loading one more lower changes the total to 81.035084 or
81.040050. A decrease of incremental work is compatible
with a positive total.

Each setting uses two million simulated trials. The 99%
allowance over fifteen input and four withheld rates is
√(log(38/.01)/(2n)) + 10⁻⁸ in the empty guide. Multiply
the term under the root by 121 for the separate 60 and
61 column banks. This gives a second 99% family. Comparing
occupied counts with the empty-bank forecast uses both
families, hence at least 98% simultaneous coverage by
addition of the two risks. The [tests](test_receivers.py)
also compare every pitch block directly with the individual
site operator.
