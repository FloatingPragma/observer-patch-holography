# Can a live charged comparison imitate the mass reference?

**Yes for the sign alone. One extra charge reading at A removes it.**
On the [opposed pulses](q_ruler.md), activating AB in the proposed
[split action](../joint_field/ACTION.md) gives a larger apparent sum
on AC than on AD. After subtracting charge transport, every disjoint
matching of such contacts gives zero. This is an exact test of an
extension. The registered free response supplies the baseline.

[Exact coefficients and launch checks](test_q_live_ruler.py) ·
[Single-contact derivation](live_pilot.md)

## 2a · Which records to compare

Use the [four sharp closures and displaced copies](q_strip.md) with the
same Level 202 registration and units. After field record one apply
opposite signs of q minus b on fresh copies. Keep the stocks parked to
lag one (record two). Only for the next interval supply a fixed disjoint
matching, electric and exchange terms together followed by the magnetic
shear. Keep all trials. Take half the positive-minus-negative difference
of terminal means. At each active oriented edge s read the change in
charge of its first holder in thirds. Since its only transfer is on s,
this gives the direct signed current nₛ. Subtract it from that edge's
electric answer before computing the [twelve-link sum S](q_ruler.md#distinguish-an-altered-spring).
The outgoing Gauss sum is an alternative charge check.

Let C be link by face incidence, A the diagonal face weights and h=1/3.
During the electric factor the flux derivative is −h CᵀE. Exchange
translates E with flux fixed. Integrating, then applying the magnetic
shear, gives the signed live correction to the parked electric answer

    n − h² C A⁻¹ Cᵀ t,

where t is the integral of the signed current accumulated since entry
to that factor, in the same unit exposure. This is the [final and
integrated transfer identity](../joint_field/FIRST.md). No intermediate
reading of t is required. Disjoint electric contacts commute, so their
columns add. In each sharp incident order the transfer probabilities
depend only on that contact's electric distribution. The two pilots
translate this distribution only on the rims of Q and BK, since their
lag-one potential increments are +1 and −1 there and zero elsewhere.
Thus t is supported on those rims even with correlated field noise.

After subtracting n, the extra potential −h² A⁻¹ Cᵀ t is supported
on those two faces and their neighbours. The reference face 10 stays
quiet. Summing with weights Aᵢ = 6Kᵢ gives zero since each active link
enters its two faces with opposite signs. The parked sum also vanishes.
The twelve records therefore give **S = 0** on every word. The proof
uses the raw potential units and identical calibrations across signs.
Errors ε per signed link and γ per signed current cost at most
48(ε+γ) per sum. No common proper duration is assumed.

## Control · Leave the current in

Activate just A→B (1597177764→1597177784), directed from M to BK.
The tree used for S traverses this link backwards with total weight
seven. Hence the uncorrected sum is −7n_AB. On AD and AC the
charge jump is +4. At lag one the respective incoming electric means
are −161/162 and −77/162, plus the pilot sign ±1.

The sign of the false signal is exact for any common finite Gaussian
variance. Put g = π/4, β = 4/108 and d = β(mean + 2) using the mean
without pilot. For a centred Gaussian detuning fluctuation ξ of variance
σ², the hop probability is the average of
g² sinc²(√(g² + (d ± β + ξ)²)), with sinc x = sin(x)/x.
For two independent uniform unit directions in three dimensions let
X be the sum of their first coordinates and Z the sum of their last.
The spherical average of exp(i k·u) is sinc |k|, by integrating the
uniform projection. Squaring, averaging ξ and differencing the signs gives

    n_AB = −4g² E[cos(g X) exp(−σ² Z²/2) sin(d Z) sin(β Z)].

Reflection of the first coordinates removes the odd term in X.
Here |X|,|Z| ≤ 2, cos(g X) ≥ 0 and 0 < 2d_AD < 2d_AC < 1/8.
Thus n_AC < n_AD < 0 (subscripts denote the closure on this AB
contact). The uncorrected S_AC − S_AD is strictly positive, just the
sign of the [conditional area prediction](q_ruler.md#a-signed-prediction-on-the-four-preparations).
For a numerical control, directly average the two detuned hop rates
by Gaussian quadrature. At supplied electric standard deviations 3,
6 and 30 in thirds, the false differences are about .006843, .006639
and .002916. Orders 16 and 48 agree to the displayed precision. These
are controls on the sign, without an achieved resolution claim.
Even without subtraction, AB alone cannot shift the Q rim 7413→7458.
A positive diagonal shift at Q would lower that reading.

**2b · Scope.** With the stated charge check the split visit fails
the required nonzero difference. Zero S alone allows equal local mass
shifts. Feedback, a different coupling during the magnetic operation,
and a separate massive species require other tests. Neither a clock
ratio nor a gravitational response is inferred here.
