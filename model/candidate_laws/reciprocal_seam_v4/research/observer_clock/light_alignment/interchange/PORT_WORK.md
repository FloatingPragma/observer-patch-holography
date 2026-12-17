# Can the observers measure the third local direction?

**The extra port response is static.** The sum of the three
outgoing pulses persists at its source. A receiver on any
other link sees zero from that sum at every count. The same
receivers do see individual pulses. A third independent
component in the local record therefore need not be a
third direction of travel.

[Design](PRICE_PLAN.md) · [Calculation](port_work.py) ·
[Tests](test_port_work.py) · [Frequency alternatives](EXTRA_TURNS.md)

## Which work comparison?

Use the [same registered Level 4 contacts and clocks](README.md).
The four observers take all three neighbours in increasing order.

| Observer | Neighbours | Static | Moving | Immediate debit | Electric square |
| --- | --- | ---: | ---: | ---: | ---: |
| 1207 | 1204, 1205, 1206 | .898388 | 0 | .999078 | 1 |
| 1204 | 1172, 1192, 1207 | .862383 | 0 | .998648 | 1 |
| 1197 | 1189, 1194, 1199 | .900384 | 0 | .999047 | 1 |
| 1189 | 1191, 1197, 1210 | .862688 | 0 | .998647 | 1 |

The columns give the predicted aligned [difference probability](DIRECTIONS.md)
for four possible rules on the resident memory. Each rule
uses unit axes with the inner products of the normalized
writes under its quadratic comparison. Determine the
inner products by subtracting the cost of the difference
of two writes from the sum of their costs and dividing
by two. Normalize by the two individual lengths.
The determinant of this matrix gives the port prediction.
The replay also applies the six Pauli operations to a
two-state memory. Only the last column predicts an exact
minus sign. The estimates for intermediate probabilities
describe the aligned exchange alone. Those operations
can retain evidence of a path in the memory.

Use fresh blanks and the same reciprocal pair source on
each spoke. Take j = 3 in thirds outward at 1207 and 1204,
and −3 at 1197 and 1189. A difference of two outward writes
is a route between the leaves via the hub. Hold the
endpoints after release. Each calibration uses a single
opposite pair. Sums of pulse responses are formed from
separate trials. The observer never has to put three
identical charges at one holder.

In the [field representation](../joint_price/SPECTRUM.md),
let P select gradients and let u run over the positive
axes at frequencies θ. The static part of the price of
a write J is χ‖PJ‖². The moving part at launch is the
sum of χ(θ/sin θ)|u·J|². Their sum is the principal
generator's mean sharp debit, relative to the blank.
The free electric comparison χ‖J‖² instead weights each
projection equally. The latter is the quadratic invariant
evaluated at release with zero added face flux. These
are different calibrations of the moving contribution.

The three signed columns sum to a gradient supported on
the incident links, since they are the differences of a
potential supported at the hub. The two free shears leave
that sum fixed. Consequently the moving form always has
rank at most two, even with all 1677 oscillators. The
calculation checks zero curl exactly and also advances
the individual pulses. Among the enrolled remote links
the largest single response exceeds .30 per unit at each
source. The summed response has magnitude below 10⁻¹³.
The electric square includes the gradient. It gives
perpendicular directions because the links have disjoint
support. This recovers a rule for the port memories.
Rotating each local triad separately preserves the data.
Assigning Pauli operators, or identifying a direction
with the spin of the transported charge, requires more
than these measurements.

## Can later records predict the sharp bill?

For each outgoing pulse take the [electric differences](../pair_source/PULSE.md)
per unit on the three local links at counts 1 through 30.
Use the matched releases and unchanged incoming fluctuations
of that experiment. Withhold the reading at release and
every work reading. On one response axis put y = sin²(θ/2).
The spectral bound gives 0 ≤ y ≤ 1/3. The normalized reading
at count k is xₖ = cos((k+1/2)θ)/cos(θ/2), including
x₀ = 1. Thus (xₖ₋₁ + xₖ)/2 = cos(kθ).

Define Cₘ = binom(2m,m)/(m+1). The binomial expansion of
(2−2 cos θ)ᵐ followed by this last identity gives

    4ᵐ yᵐ = Cₘ (x₀ − Lₘ),
    Lₘ = Σₖ₌₁…ₘ (−1)ᵏ⁺¹ [binom(2m,m−k)−binom(2m,m−k−1)] xₖ / Cₘ.

The coefficient magnitudes telescope to m. Replacing x₀
by Lₙ costs at most β = (4/3)ⁿ/Cₙ. This predicts the
electric comparison from delayed readings.

For the price use θ/sin θ = asin(√y)/√(y(1−y)). Its
power series starts at 1. Differentiating gives
2y(1−y)f′(y) = 1−(1−2y)f(y), so the coefficient of yᵐ
is 4ᵐ/((2m+1) binom(2m,m)). The coefficients decrease.
Substituting the identity above through order n gives
the predictor

    Lₙ + Σₘ₌₁…ₙ (Lₙ−Lₘ)/((2m+1)(m+1)).

The omitted tail is at most 1/(2·3ⁿ). The substitution
costs at most 2β since the positive weights sum to
less than one. The same operator bound applies to each
matrix entry by orthogonality. At n = 30 the two errors
are below 1.47 × 10⁻¹² and 2.94 × 10⁻¹². An absolute
error δ in each normalized mean adds at most 30δ and
40δ respectively, using the computed coefficient sums.
Multiply by χj² = 1/12 to obtain a single price. Allow
four times the entry bound for a difference route.

The direct calculation displaces each oscillator along
each of the six routes per observer. The 24 predicted
mean prices agree within 10⁻¹² radians per matched count.
For instance 1207 to 1204 costs .08700218 and 1205 to
1204 via 1207 costs .17612602, rounded. This compares
calculated expectations on the same field. The errors
above bound finite windows and specified reading errors.
The numerical replay uses floating point. No independent
experiment measured those means. Another positive
generator gives identical integer clock readings and
changes every bill by over .19. The [finite register](EXTRA_TURNS.md)
tests this ambiguity without estimating an unbounded mean.
