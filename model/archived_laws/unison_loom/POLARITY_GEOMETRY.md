# What does a ruler made of three reports measure?

**2a · Local measurements.** One observer can compare
three nearby detector settings. At five listeners those
settings vary independently through zero on legal Loom
preparations. How well the three reports distinguish
nearby settings gives a three-dimensional statistical
metric. A correlated forecast and an independent one
are very hard to distinguish on one trial.

**2b · Shared geometry.** A proposed source is the
uncertainty in the electric kick. With the same rule on
one settled sphere, three listeners have positive source
values and three different curvature signs. A common
positive conversion to this curvature fails. Identifying
a physical ruler and the corresponding local energy
requires another comparison.

[Measured inputs](POLARITY.md) · [Exact counts](polarity_region.json)
· [Tests](test_polarity.py) · [Scalar proofs](Polarity.lean)
· [Physical target](GRAVITY.md)

## Which comparisons are possible?

Hold the comparator choices fixed and vary the first
opening contrasts. Keep the phase reference fixed on
each of the three doublets. A regular centre means that
all three signed heights pass through zero together and
can be set independently nearby. The actual detector
samples need not have zero mean.

[The certificate](polarity_support.py) uses the two
ordered turns from the first preparation to write 3.
It holds every other first contrast at the recorded
value, using the exact binary readings with the
specified square root of three. At three adjustable
seams solve for zero heights. The search centres and
the six selected columns are in the code. The adjustable
intervals preserve the first signs. Continuous openings
have positive density on neighbourhoods of these points.
The same comparison words and consent witnesses remain
legal. Varying the settings defines a response family,
without treating these other settings as observed runs.

Use 224-bit ball arithmetic for the generators, loop
products and their derivatives. The upper right block
of the exponential of a matrix with diagonal blocks A
and upper block B gives the derivative of exp at A in
direction B, by expanding its powers. For the three
heights w let V be the Jacobian at trial centre v
and J its enclosure in the box of radius \(r=10^{-28}\).
Each row i satisfies
\[
 |(V^{-1}w(v))_i|/r+\sum_j|(I-V^{-1}J)_{ij}|<1 .
\]
Thus subtracting \(V^{-1}w\) maps the closed box
strictly into itself and contracts in the maximum norm.
Both the three-height determinant and the six by six
determinant for heights and phases exclude zero there.
The inverse function theorem gives the required chart
with the three phases held fixed. Changing the gains at
launch 2 adds only constants to those phases. The check
therefore covers every branch of the counted law.
[Enclosures](polarity_support.json) include rounded
summaries. The program tests the intervals before rounding.

## The geometry of the joint reading

Use one question returning all three complex doublets.
Do not assume a maximum over other instruments as in the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
proposition **prop:ruler**. For each i rotate out the
known phase, reverse the imaginary axis and divide by
\(\sqrt3\). Call the resulting pair of readings \(b_i\).
Put \(x_i=2w_i/\sqrt3\). Given circulation \(n_i\),
the conditional mean is \(x_i u_i\), where
\(u_i=(\cos(n_i/6),\sin(n_i/6))\). At zero all six
coordinates are independent standard normals. Use the
counted joint law, independent of x in this chart. Then
\[
 \frac{p_x}{p_0}= \mathbb E_n
 \exp\left(\sum_i x_i u_i^T b_i-\tfrac12\sum_i x_i^2\right).
\]
Write \(a_i=\mathbb E u_i\) and \(M_{ij}=\mathbb E u_i u_j^T\).
Embed the distributions as \(F=2\sqrt{p_x/p_0}\)
in the space with inner product \(\mathbb E_0[fg]\).
Differentiation gives the Fisher metric. Here the finite
mixture has bounded shifts and all required moments exist.
At zero,
\[
 F_i=a_i^T b_i,\qquad
 F_{ij}=b_i^T(M_{ij}-a_i a_j^T/2)b_j-\delta_{ij}.
\]
The metric is diagonal with \(g_{ii}=|a_i|^2>0\).
Indeed \(|n_i|\le6\) so every cosine is positive.
The second derivatives are even under simultaneous
reversal of the readings, hence normal to all tangents.
For distinct i and j the two diagonal derivatives
depend on independent readings and have expectations
\(-g_{ii}/2\) and \(-g_{jj}/2\). The mixed derivative
has squared norm \(\|M_{ij}-a_i a_j^T/2\|_F^2\).
The Gauss equation gives the sectional curvature
\[
 K_{ij}=\frac{\langle F_{ii},F_{jj}\rangle-\|F_{ij}\|^2}
                   {g_{ii}g_{jj}}
 =\frac{\langle M_{ij},a_i a_j^T-M_{ij}\rangle_F}
 {|a_i|^2 |a_j|^2}.
\]
Independence gives zero. For the [joint counts](polarity_region.py)
test pairwise independence by integer products and
enclose the remaining signs at 160 bits. A separate
calculation integrates the derivatives at all 729
six-dimensional products of the nodes \(0,\pm\sqrt3\)
with weights \(2/3,1/6,1/6\). These reproduce all normal
moments through degree four, sufficient for the products.

### Where the signs differ

K denotes the sum over the three coordinate planes.
U is the kinetic spread on the union of the rings.
Each line has its own nearby centre, even on one sphere.

| Settlement | Home | Compatible triples | U | K |
| --- | ---: | ---: | ---: | ---: |
| L2-6093 | 0 | 8 | 22295/442368 | 0 |
| L2-6093 | 4 | 20 | 3601947/102760448 | +8.594 × 10⁻⁹ |
| L2-6093 | 67 | 9 | 121895/3145728 | −2.701 × 10⁻⁸ |
| L2-7093 | 0 | 6 | 35/768 | 0 |
| L1-9092 | 31 | 64 | 169579/1769472 | +1.816 × 10⁻⁷ |

Across 1,164 admitted questions the formula gives
88 positive sums, 56 negative and 1,020 zero. Of the
zeros 915 have positive U. The five charts above
have the support proof. Elsewhere these are signs for
the analytic response family only. No frequency or
observed curvature at a common spacetime event is
inferred from this selection.

## What does the admission rule change?

First retain just one binary choice X of mean m. Rotate
to the midpoint and use coordinates \(z_i=x_i\cos\delta_i\),
where \(\delta_i=(n_{i,+}-n_{i,-})/12\).
The real and odd readings \(A_i,B_i\) have means
\((z_i,Xt_i z_i)\) with \(t_i=\tan\delta_i\).
The preceding calculation in these coordinates gives
\[
 K_{ij}=\frac{-(1-m^2)t_i^2t_j^2}
 {(1+m^2t_i^2)(1+m^2t_j^2)} .
\]
For example the mean vector per unit z is \((1,mt_i)\).
Only the lower right entry of the cross moment differs
from the product of the means. This proves the formula
also for unequal prior odds. Known signs give zero.
At L1-9092 home 31 withholding only sign 53 with fair
odds gives \(-\tan^4(1/12)\) in the first plane.
With the local receipts and all compatible choices,
25,769,803,776 words on 35 unresolved signs survive.
The sum is positive. After one more import the triple is
known and the fixed-phase metric is flat. These are
different questions about the same transfers.

For a second control always report \(A_1\). Include
\(A_2,A_3\) just when \(|B_1|<|N|\) with N the
independent standardized [blank](POLARITY.md). Keep
the admission bit and discard both values in the
comparison. The sum and difference of N and \(B_1\)
are independent given X. Equal signs of the two
give admission. Thus
\[
 Q=\tfrac12-\tfrac12\operatorname{erf}^2(t_1z_1/2),\quad
 Q'(0)=0,\qquad Q''(0)=-t_1^2/\pi .
\]
The first metric entry is \(1+Q'^2/[Q(1-Q)]\) and
the other two are Q. In proper first-coordinate length
the transverse scale is \(\sqrt Q\). At zero the first
derivative vanishes and the first metric entry is one.
So \(K_{12}=K_{13}=-Q''(0)/(2Q(0))=t_1^2/\pi\),
\(K_{23}=0\). Admitting the complementary reports
reverses the sign. A gate alone does not identify a
physical curvature.

There is a separate entropy calculation. At fair odds
let \(\gamma=\sum t_i^2 z_i^2\). The average relative
entropy of the two normal shifts against unshifted noise
is \(\gamma/2\). Splitting the log ratio at the mixture
density p gives
\[
 \gamma/2=I(X;B)+D(p\Vert p_0),\qquad
 0\le D(p\Vert p_0)\le\chi^2(p,p_0)=\cosh\gamma-1 .
\]
The last identity follows by integrating the squared
mixture likelihood ratio. For \(B_1\) alone, information
in nats divided by \(1/2-Q\) tends to \(\pi\) as its
nonzero shift tends to zero. This concerns information
about the sign. Identifying it with the physical entropy
of a ball is a separate hypothesis.

## How much can one report tell us?

For any allowed heights compare the joint three-doublet
distribution P with the product R of its exact marginals.
Both include all the one-loop effects. Each conditional
complex mean has length at most two with component noise
variance three. It suffices to use length two everywhere.
Scaling each pair by its signed height and adding independent
noise to restore variance three recovers the actual detector
from this maximal one under either hypothesis. No decision
can improve by that common processing.

Here is a finite upper bound that uses the same counted
law. On the product of the circulation supports let
\(d_n\) be joint mass minus product mass. Write \(v_n\)
for the six-vector of maximal means centered at the
common average and \(V=\mathbb E\|v_n\|^2\) under R's
mixing weights. With g the normal density at this average,
Jensen's inequality gives \(R/g\ge\exp(-V/6)\).
Integrating the squared difference divided by g now gives
\[
 D(P\Vert R)\le\chi^2(P,R)\le
 e^{V/6}\sum_{n,m}d_nd_m\exp(v_n^T v_m/3).
\]
Indeed two shifted normal likelihood ratios against g
have product expectation \(\exp(v_n^T v_m/3)\).
[The calculation](polarity_resolution.py) uses integer
weights before division, 128-bit balls and one matrix
per corner. A [two-point control](test_polarity.py)
evaluates the integral independently.

The [bounds](polarity_resolution.json) sum to less than
0.00000248 nats on L1 and 0.00007685 on L2 for the
individual conditional comparisons. The sums do not
bound the full joint journal. The largest single bound
is below 0.00005603 at L2-8093 home 171. At equal odds,
the best success probability is one half plus one
quarter of the integral of the absolute density
difference. Cauchy-Schwarz bounds that integral by
the square root of the chi-squared divergence. Hence
**even the best single trial stays below 50.19%** for
each admitted question. This bound concerns these
three loop reports. An electric measurement, a different
preparation or repeated trials require their own tests.

## Which gravity premise fails?

Use one spatial cut with zero extrinsic curvature at
the centre. The Gauss constraint gives \(G_{nn}\)
equal to half the spatial scalar curvature, the sum
of the three sectional curvatures. Compare with a flat
reference at the same cosmological constant and
extrinsic data. Under a common length unit L, identifying
this difference with the statistical reading would give
\(\Delta(G_{nn}-\Lambda)=K/L^2\). Equivalently the same
reference contribution can cancel in a difference at
fixed background curvature. This identification is an
assumption about the ruler.

The [entropy and area implication](GRAVITY_ENTROPY.md)
would require \(\eta\,\Delta G_{nn}=2\pi\Delta T_{nn}\)
in the exact limit. If the entire source change is a
common positive multiple of U, this requires
\(\eta K=cU\) with positive c and \(\eta\). At the
certified flat or negative examples even an allowed
error smaller than cU cannot suffice. This excludes
that proposed conversion for the joint doublet ruler.
It leaves other rulers and other source definitions open.
[Lean](Polarity.lean) checks the algebraic signs,
variance identities and error implication. The geometric
derivations and numerical certificates are separate.

The paper's **thm:central-einstein** uses one calibrated
null drive in all frames, a common family of cuts,
a clock rate tied to the angular opening and an
independent source action. The rank-one opening above
supplies only a spatial derivative for a chosen question.
The missing comparison is an independently timed range
or area response to that same measured source, with its
clock and normalization fixed across the preparations.
The [two radar continuations](IMPULSE_RADAR.md) still
predict opposite motions. No expansion rate, attractive
force or particle assignment follows from these three
reports.
