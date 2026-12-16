# What the work switch can distinguish

[Experiment](README.md) · [Count calculation](response.py) ·
[Field calculation](bands.py) · [Tests](test_recoil.py) · [Scalar checks](Recoil.lean)

## Impulse on the stationary line

Use one [balanced contact](../mobile/RESPONSE.md) with
generator H, lowest energy E and state ψ in the scalar
description. Internal labels and the port memory can
be expressed in transported frames on this single link.
Let Z multiply the root by +1 and the tip by −1. Apply
the sign without measuring occupancy. The work switch
compares the output of this impulse with the input line.
Set M = H−E and let μ be its spectral probabilities on
w = Zψ. Prices are in radians per matched count.

The [positive register](../joint_price/SUPPLY.md) with
the column for Zψ gives a refusal probability μ((h,∞))
on credit h. At the lower credit test, read the remaining
balance. A response with no debit is elastic. The
positive low interval below 1.35 and the high interval
above 1.45 are separated by a guard interval. A small
input width can be placed above 1.35 or below 1.45 to
avoid losing the corresponding weight. The stated lower
gap separates the zero debit on the isolated input.
All refusals count. These predictions assume the ideal
collective switch on each total-energy sector.

At exact balance swapping the two positions and
reversing the field fixes the unique ground ray and
reverses Z, giving ⟨ψ,Zψ⟩ = 0. Every weight then has
frequency at least the proved gap D. In the midpoint
coordinates the only term that fails to commute with
Z is −gX, the transported swap term. Hence

    M Zψ = 2g Z Xψ,
    m = ∫ ω dμ = 2g ⟨X⟩,    m₂ = ∫ ω² dμ = 4g².

The [response coefficient](../mobile/RESPONSE.md)
S equals ∫ dμ/ω. It is measured using the price under
a static bias, independently of the swap frequency.

## What one frequency would imply

A single frequency requires mS = 1. More strongly,

    ∫ (ω−m)²/ω dμ = m² S−m,     Var = m₂−m².

Subtract Var/L with L = 1.35. Only ω < L can make a
positive contribution. There the integrand is at most
m₂(1/D−1/L), since D ≤ ω ≤ L < m. Dividing by this
upper bound gives a low weight floor. Also the lowest
frequency in the support is at most Var/(m² S−m).
For U = 1.45 < m, one-sided Chebyshev gives high
weight at least (m−U)²/(Var+(m−U)²). To see this,
apply the squared deviation bound to the variable
ω−m−Var/(m−U) on ω ≤ U. All the lower bounds use a
lower estimate of m and S and the corresponding upper
estimate of Var, on the checked domain mS > 1.

Use 2²² releases per contact to count negative swap
outcomes. Enclose the success probability using the
full ground-vector residual. Map each endpoint to the
binomial count with the same uniform quantile, seed
12041197. From the upper negative count take the
one-sided .995 beta limit. The union error for two
contacts is at most .01 under the declared independent
trial law. The [calibrated static receipt](../mobile/READOUT.md)
leaves a bias below its width. Allow the corresponding
rotation of the ground projection in the negative rate
and widen both prices by that width. The response
uses the tip increment 1/432, the two measured activations
and D = .04. The inference concerns exact balance as
recovered within those intervals. Its synthetic count
ranges are a sensitivity test.

## Independent calculation including all field modes

Use the full-space [residual and tail bounds](../joint_price/SPECTRUM.md)
and [finite-time propagator](../carrier_test/flight.py).
Take a computed ground trial with angle error η and price
error ε. Let d be the possible tip detuning after the
new stationary purchases at either 12 or 18. The change
of the operator has norm at most d and its minimum
changes by at most d. With gap lower bound Δ after
reducing the calculated separation by 2d, the angle
change is at most d/Δ. Indeed project the original
ground equation onto the perturbed excited space and
invert there at the original energy. Its denominator
is at least Δ. Thus allow vector error √2(η+d/Δ)
and centered operator error ε+2d. The elastic weight
is at most (2d/Δ)² by the projection angle.

For the low response use r = 2, p = 2g and

    q(x) = r² (p−x)/(p(r+x)²),
    F(x) = (1−x/L) q(x)².

For x ≥ 0 the magnitude of q is at most one. Its
negative extremum has magnitude r²/(4p(r+p)), below
one at both rates. F lies below the indicator of
[0,L). Compute its expectation as the inner product
of q(M)w and (1−M/L)q(M)w. Two successive solves with
M+r suffice. Each step divides the sum of input error,
finite residual, omitted-mode residual and centered
operator error times the solution norm by r. This
uses positivity of the **full** M. Subtract the entire
possible elastic weight.

For the high response let x = cos ω, y = cos p and
h = cos U. Use

    q(x) = (x−y)/(1+|y|) × ((1−x)/2)²,
    F(x) = (h−x) q(x)²/(1+h).

For ω ≤ U this is nonpositive. Elsewhere it is at
most one, even for arbitrarily high frequencies giving
the same cosine. Compute the two inner-product columns
in the Chebyshev basis. Through degree four the
columns use just cos(kM)w for k from zero to four.
These are the real parts of the propagated vectors
in the real single-link representation. At count k
allow the full propagated error and k(ε+2d) for the
generator difference by the integrated evolution
equation. Multiply each column error by the absolute
coefficient. Forming the short columns before taking
their inner product is important. Direct summation of
individually bounded return amplitudes lost the sign
in the first half-rate test.

For either test an inner product of approximate vectors
a,b with norm errors u,v has error at most
u‖b‖+v‖a‖+uv. The bounds control truncation, residual
static bias and unbounded frequencies. Floating-point
rounding in the numerical inputs is not enclosed.
