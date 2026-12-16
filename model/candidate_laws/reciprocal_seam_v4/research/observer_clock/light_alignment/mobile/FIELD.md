# Why is there an energy floor when every link is open?

**One charged input with unrestricted motion on the enrolled
chart pays at least .0026004 above its cheapest held placement.**
The argument uses the whole transverse field. It allows arbitrary
finite internal label and memory spaces with unitary transport on
each hop, including the [interchange instrument](../interchange/PROOF.md).

[Experiment](README.md) · [Measured inputs](READOUT.md) ·
[Calculation](bounds.py) · [Scalar identities](Mobile.lean)

## One mobile charge

Use the [continuous action](../joint_price/SPECTRUM.md). Keep
all 1677 oscillators, including those outside the travel area.
Use their common vacuum as the origin in each charge placement.
The longitudinal field is the minimum for that placement and
its stationary opposite. The squared norm of that field times
χ = 1/108 is the static price. Write Vᵢ for this price including
any declared static controller. Subtract the smallest Vᵢ.

Let ψᵢ be the component at i, with Σᵢ ‖ψᵢ‖² = 1. Use real
mode columns uₘ on the registered electric links. In these
coordinates the price is the sum of

* Σᵢ (Vᵢ−min V) ‖ψᵢ‖²,
* Σᵢ Σₘ θₘ ‖bₘψᵢ‖² for the annihilators bₘ,
* g Σₑ ‖ψⱼ−Tₑψᵢ‖² with g = π/4, one term per active link i→j.

Tₑ acts by the chosen internal unitary and translates oscillator
m by αₘₑ = ±√(c/sin θₘ) uₘₑ with c = 9χ = 1/12. Reversal
uses its adjoint. This is precisely the transverse part of a
full signed charge write. The longitudinal projection gives
the change between the two static fields. Thus changing a
stationary partner affects only V when the active domain,
link operations and measured frequencies are fixed.
No common origin obtained by summing writes along paths
is required. Circuits can leave a circulation. The finite
direct sum of oscillator operators has compact resolvent,
and the hopping sum is bounded. The minimum exists.

## Pay each link once

For each active link e use the field combination

    Lₑ = Σₘ √θₘ uₘₑ bₘ,    kₑ = Σₘ θₘ uₘₑ².

The sum of ‖Lₑψᵢ‖² over *all* electric links equals the
entire oscillator price at i by orthonormality. Assign to
each active link only its own term at the two endpoints.
The assigned sum is bounded by the actual price, including
at a three-port junction. Reserve 1/4 of the hopping
coefficient to control spatial variation. Use 1/2 for
the following local estimate. This spends less than g.

Put t = Σₘ uₘₑ². Observers know t = 1−Bₑ/c from the held
minimum debit Bₑ between neighbours with the controller off.
A bridge has t = 0 and contributes no local estimate.
Otherwise [the frequency bounds](../pair_source/PULSE.md)
give t/20 ≤ k ≤ 5t/4, writing k = kₑ. The combination
Lₑ/√k is a normalized oscillator. Its displacement on
crossing has magnitude

    √(c/k) Σₘ √(θₘ/sin θₘ) uₘₑ² ≥ √(c/k) t.

Translate the j component back by Tₑ. The occupied modes
at the two ends now have different vacuum projections
P and Q on this one oscillator, tensored with identity
on all spectators. Their vacuum amplitudes overlap by
s ≤ exp(−ct²/(2k)). Each number operator bounds the
complement of its vacuum projection from below.

The two-component price is therefore bounded below by
the block matrix with diagonal 1/2+k(I−P), 1/2+k(I−Q)
and off-diagonal −I/2. Off the span of the two vacua
the lower bound is k. In their span subtract the midpoint
(1+k)/2. Squaring gives diagonal (1+k²)/4 and cross
term k(P+Q−I)/2. The latter has norm ks/2 since P and Q
are projections onto two unit vectors with overlap s.
For this link the cost per sum of endpoint weights
is at least

    (1+k−√(1+k²+2ks))/2
    ≥ k(1−s)/(2(1+k))
    ≥ ct²/(2(1+k)(2+ct²/k)).

Here the first inequality rationalizes the difference,
and the last uses exp(x) ≥ 1+x. The denominator is convex
in k, so one endpoint maximizes it. Both endpoint formulas
increase with t. For each upper receipt B⁺ set
z = max(0, 1−B⁺/c). The code takes the smaller of

    a b z² / (2(b+a z)(24a+b z))    for (a,b) = (1,20), (5,4).

Round down to multiples of 10⁻¹². The [Lean identities](Mobile.lean)
check the difference of squares and the secant remainder.
Raising any oscillator frequency by whole turns while
keeping its number operator and displacement fixed can
only raise the price. Use the principal values for the
lower bound in that case.

## The locations with no local cost

Add the incident bounds at each holder to form Wᵢ. For
the uncompensated test add max(0, Vᵢ⁻−min V⁺) rounded down.
By the reverse triangle inequality, a unit vector of
nonnegative magnitudes xᵢ = ‖ψᵢ‖ has price at least

    Σᵢ Wᵢ xᵢ² + (1/4) Σᵢⱼ (xᵢ−xⱼ)².

For any strictly positive vector v, subtract the diagonal
contribution (1/4) Σⱼ (vᵢ−vⱼ)/vᵢ at each i from this
Laplacian term. Each edge leaves the nonnegative remainder
(vⱼxᵢ−vᵢxⱼ)²/(4vᵢvⱼ). The smallest resulting diagonal
bound works on the entire space. The solver proposes
integer v and each ratio is checked by integer division.
This step matters because 261 holders have Wᵢ = 0 before
adding the static potential. Ignoring the price of leaving
that subset would give only zero.

## An upper bound including escape

Take the largest connected set of active bridges. Use the
ground vector of its scalar Laplacian with the **full**
degrees on its diagonal, rounded to integers. Put zero
outside this set. On the tree, carry one internal input
along the unique path from a root to each component. Use
the field vacuum everywhere. The bridge displacements
vanish, so internal links cost g times the squared
amplitude difference. Every hop to an omitted site costs
g times the corresponding occupied weight. The code
counts all these terms and uses g < 11/14 and the exact
integer norm. This yields .050731740 rounded up before
adding the residual variation of the balanced controller.
Allowing that variation still gives less than .050732.

Cutting the escape links would instead give an exact
zero for a uniform input on the isolated tree at equal
static prices. The disconnected test changes the
instrument. The lower bound concerns the connected chart.
