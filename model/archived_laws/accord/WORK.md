# A conserved work record changes the gravity test

21 December 2026 · Conditional 2b · [Clock calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/accord/GRAVITY.md) · [Finite implications](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/accord/Accord.lean)

**Decisive distinction.** A source price carried with a region can
measure a change of its total work. A gravity test on the region
uses the change of its density per proper volume. Confusing the two
changes the predicted ratio of the first two clock responses.

Let the background spatial curvature be $K=1/R^2$, and take
$f=\delta\log A$ for a spatial scale A. On the reciprocal reading
$f=-\delta\log N$. Consider the same identified small material cell
of reference volume $V_0$ in two preparations. Its proper volume
changes by $3fV_0$. The cell need not be the ball whose rim is
moved to keep its volume fixed in the entropy test.

If the independently recorded work addition is
$V_0q=\delta(\rho V)+p_0\,\delta V$, the proper energy density
changes by

$$\delta\rho=q-3(\rho_0+p_0)f.$$

For pressureless matter this just differentiates energy divided
by volume. For a fluid it assumes the stated pressure work and
no missing flux. A change of labels or which cells are compared
requires its own transport correction. Already for a constant
background density, dividing by the reference volume alone misses
the second term.

Take $c=4\pi G$, $h=\rho_0+p_0$, $L=-\Delta f$ on the reference.
The scalar constraint from [weighted fixed-volume area](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/accord/GRAVITY.md)
has the **same residual**, including error, in either expression

$$
 L-3Kf-c\,\delta\rho = L-cq +3(ch-K)f .
$$

This is a local first-order identity. If $ch=K$, a conserved-work
comparison should give the **ordinary Poisson response** $L=cq$
even on the round branch. A sufficient independent test of the
cancellation would be a nonzero uniform dilation admitted at zero
added work, with zero Laplacian and the same scalar constraint.
The [Lean file](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/accord/Accord.lean) checks the residual, this sufficient
test, the equivalence and the two-mode incompatibility. An
arbitrary additive constant in a graph potential does not
demonstrate that a physical uniform dilation is admitted.

There is a familiar conditional example. For an Einstein static
reference with perfect fluid and a cosmological constant the
background equations give $4\pi G(\rho_0+p_0)=K$.
[Barrow, Ellis, Maartens and Tsagas, equation 8, with vanishing
scalar kinetic energy](https://arxiv.org/pdf/gr-qc/0302094#page=2).
Using that equation would assume the background relation. It
does not establish it from OPH, imply stability, or impose an
Einstein static universe on an expanding reconstruction.

## A minimal discrimination

With an independent spatial harmonic identification $\ell=2j$, take
the ratio of the j=1 and j=2 responses to equal positive *coefficients*
of the named input. The profiles need compensating deficits on a
closed region. Their integrated homogeneous parts vanish.

| Independently calibrated input | Divisors after scaling by $R^2$ | Ratio |
|---|---|---:|
| Proper density change | 8−3, 24−3 | 4.2 |
| Added work per reference volume when $ch=K$ | 8, 24 | 3 |

These cannot both hold at one nonzero response after changing
a common gain. For a conserved work source with $ch$ unknown
the divisors are $8+3R^2(ch-K)$ and $24+3R^2(ch-K)$.
Measure the material volume change and boundary work, or
independently bound that correction, before interpreting the ratio.

## Consequence for a simpler repair

Suppose every service at x sends the same amount per unit of
symmetric link weight to every neighbour. Let $U_x$ be the total
amount per weight emitted by x over the history. Summing all signed
receipts gives exactly

$$
 q_{\rm open}(x)-q_{\rm final}(x)=
 \sum_y w_{xy}(U_x-U_y).
$$

For two preparations with the same final residual, their difference
therefore gives an unshifted graph Laplacian for the difference of
U. On a connected graph the answer is unique up to a constant. The
right side has zero total, as required. With nonunit reference
volumes divide each row by its own volume. This deduction uses the
equal-emission premise. Ordinary pairwise balance only fixes a net
divergence. It allows a circulating current.

**What has to be read next.** Establish an independently measured
relation between cumulative service and fractional clock rate.
Test the same comparison network's transverse motion and propagation
before identifying its Laplacian with a three-dimensional one.
Check that work stays identifiable after the discrepancy vanishes.
The [current Accord run](README.md) has no such equal-emission rule,
no physical density calibration and no independent volumetric
modes. Its frequency pattern gives no reason to prefer a shifted
operator before those comparisons.

## A single-clock test of the regional weight

A separate way to test the input to the first law uses only a
released comparison, its first exit and local tick amounts. In
the round chart write $H=1/R$ and let L be the rim radius. Since
$\Delta\cos(Hr)=-3H^2\cos(Hr)$, the required W satisfies

$$-D\Delta W=\frac{3DH}{\sin(HL)}\cos(Hr),\quad W|_{\partial B}=0.$$

If the same recorded walk has generator $D\Delta$ per reference
duration and the measured local tick amount per that duration
is $N(r)=\cos(Hr)$, its expected accumulated local ticks to first
exit equal $W\sin(HL)/(3DH)$. Use a subhemisphere for positive
rates. This follows by conditioning on the first step, or by
uniqueness for the killed generator. A constant tick amount yields
a different weight at finite curvature. In the flat limit N=1
gives the familiar mean duration $(L^2-r^2)/(6D)$.

For actual finite histories let P be the within-region transition
matrix including waits, with almost sure eventual exit and finite
mean. A recorded local tick amount of conditional mean b per step
gives total mean $T=b+PT$. Test $(I-P)W$ against an independently
measured b at different starting readings, with a single calibration.
The continuation must be Markov on those readings or explicitly
include its predictive memory. No count of pending reports by itself
identifies entropy. The source, independent ranges, clock law,
normalization and entropy response remain unmeasured on Accord.

For a finite alternative let the independently read contrast be
$f_k=\cos\chi_k$ on a relative rotation. A fair choice of opposite
turns of arc $\phi_k$ on a fixed axis gives conditional mean
$f_{k+1}=p_k f_k$ in expectation, with $p_k=\cos\phi_k$. This
follows from adding the two scalar parts of quaternion products.
At first exit $\tau$ from $\chi<a$ the exact telescoping test is

$$
 f_0-\cos a=\mathbb E[f_\tau-\cos a]
 +\mathbb E\sum_{k<\tau}(1-p_k)f_k .
$$

Apply it first at a bounded stop, then use almost sure exit and
integrability. Keep the overshoot. A proper clock interpretation
would require measured increments with that conditional mean
up to one common calibration. The identity alone measures a
contrast and requires no exponentially growing branch count.
