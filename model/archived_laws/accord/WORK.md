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
