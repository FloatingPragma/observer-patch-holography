# What can two meters establish about a clock?

**2a · Conditional measurement law.** In the eight Loom
[deliveries](manifest.json), all 420 active writes admit a test of
the electric kick and 412 admit a test of the subsequent turn.
For the ideal continuous instrument, knowing the conditional means
fixes both gains almost surely on every one of those 412 intervals,
even allowing extra windings. A weight common to both terms of the
action drops out of their product. This establishes identifiability.
The [noisy comparison](PRODUCT.md) is a separate calculation.

[Action](ACTION.md) · [Analytic certificate](product_rank.py)
· [Integer checks](product_rank.json) · [Finite algebra in Lean](ProductClock.lean)
· [Score calculation](product_clock.py) · [Independent checks](test_product_clock.py)

## One action with two readings

Use the same conventions as the [Loom action](ACTION.md) and
[gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L865).
Retain Loom's kick before the turn, the ordered transfers and
the fixed charge and meter units. Let \(h_i>0\) be the proposed
time step in the chart in which the spatial weights are fixed.
Allow a positive factor \(m_i\) on the gauge action, common to
the kinetic and potential terms and to all contacts within a
write. Use a lifted link increment X. The two terms are
\[
 \frac{m_i}{2h_i}\|X\|^2-m_i h_i V(U_i).
\]
Vary the links as in the original action. The outgoing canonical
electric variable is \(E_{i+1}=m_i X/h_i\). Its incoming value
comes from the previous term with its own weight. Thus
\[
 E_{i+1}=E_i+f_iY-b_i\nabla V(U_i),\qquad
 U_{i+1}=U_i\exp(d_i E_{i+1}),\qquad
 b_i=m_i h_i,\quad d_i=h_i/m_i.
\]
It follows that \(b_i d_i=h_i^2\) and \(b_i/d_i=m_i^2\).
The same canonical momentum is carried through changes of weight.
This matters for the comparison of opening and closing readings.

In a conformal chart in D spacetime dimensions the metric volume
contributes \(a^D\) and the two inverse metrics give \(a^{-4}\).
A homogeneous gauge kinetic function adds its own factor. Thus a
time-dependent factor \(a^{D-4}/g_{\rm gauge}^2\) can enter m on
a fixed comoving mesh. This argument permits either 2+1 or 3+1
dimensions at this step. It chooses neither one. See the
[kinetic coupling example](https://link.springer.com/article/10.1140/epjc/s10052-025-14269-9).
A change of charge unit, spatial calibration, distinct weights on
the two terms or a different sampling of the continuous equation
can change the product. In fact for any positive time h, separate
potential and kinetic factors \(b/h\) and \(h/d\) reproduce b and
d exactly. This control identifies the assumption that gives the
comparison physical content.

## Can the gauge period hide a different clock?

**1 · Preparation.** Condition on the contrasts and ordered gains
of the [actual histories](manifest.json), as in [electric balance](BALANCE.md).
Use the conditional means as a mathematical test of whether two
accounts of those histories can have the same distribution. Write
i, starting at zero, indexes the interval from one opening to the
next. The readable central electric projection e satisfies
\[
 e_{i+1}-e_i=f_i-b_i Bz_i,
\]
where B is the oriented ring matrix including \(6/\deg\) and
\(z_i=(2\Im A_i-3\Im D_i)/5\) uses the triplet and doublet
trace means. Any nonzero component of \(Bz_i\) fixes b. For
ring j let \(r_j=(C^T e_{i+1})_j\) with \(C=\operatorname{sign} B\).
The [two-level determinant](DRIFT_TEST.md) gives
\[
 D_{i+1,j}\overline{D_{i,j}}\exp(i d_i r_j/2)\in\mathbb R.
\]
If the two traces are nonzero, a second d would therefore
require \((d_i-d'_i) r_j=2\pi n_j\) for an integer \(n_j\).
Two circulations with no nonzero integer relation remove every
such ambiguity. No sign of the unknown real heights is assumed.

Here is a finite check of the nondegeneracy needed by this
argument. Freeze the actual transfer ledger. The mean functions
are real analytic in the first opening contrasts, through any
finite number of subsequent writes. A nonidentity can be checked
at zero even when zero would not produce this ledger. Each
admitted sign region has an absolutely continuous contrast law.
A nontrivial real analytic zero set has measure zero. Take the
countable union over integer pairs and the finite union over
the tested intervals. The conclusion is almost sure under the
ideal instrument. It does not assign irrationality to a rounded
detector value.

At the zero argument all links stay central. Let q denote unwrapped
ring angles and \(L=5 C^T B\), integer on these two meshes. Starting
with \(q_{-1}=q_0=0\), Loom at the specified gains gives
\[
 q_{i+1}=2q_i-q_{i-1}+\tfrac13 C^T f_i-
   \tfrac6{225}L\psi(q_i),\qquad
 \psi(x)=\sin(x/3)+\sin(x/2).
\]
Each doublet trace there has modulus two. Vary the opening
contrasts on seam 0 and on the seam halfway through the sorted
list, one at a time. At the central trajectory, a traceless
first variation in either block contributes zero to its trace.
The trace in each block therefore differentiates by its central
part alone. The two derivatives obey the differentiated recurrence,
with equal initial values at −1 and 0 given by the corresponding
rows of C. The derivative of \(q_{i+1}-q_i\) is the derivative
of r divided by three. A nonzero two-row minor proves that no
fixed nontrivial integer combination of that pair is identically
zero. A nonzero derivative of the last term also certifies
\(Bz_i\) is not identically zero.

**Checks.** The [integer calculation](product_rank.py) carries
centres in units \(2^{-576}\) and absolute error radii. For
sine and cosine reduce the angle to at most 1/8, use the first
100 Taylor orders and double back. Each multiplication and
division with flooring costs at most one last unit. The error
after reduction, series and tail is bounded by
\(2+100\cdot101/2\) such units. A doubling takes e to \(3e+2\)
while e is smaller than one in absolute units. Propagate the
central and derivative errors separately using
\(|\psi'|,|\psi''|\le1\), the absolute row sum and the product
inequality. The [certificate](product_rank.json) lists the ring
pairs in temporal order. The smallest certified ratio of a minor
magnitude to its error exceeds \(2^{229}\). The corresponding
force ratio exceeds \(2^{233}\). A separate variation of the
full matrix equations on two histories checks the tangent
recurrence at the first six writes. The Lean proof covers the
integer-winding implication and the product algebra. The
analytic argument and integer enclosures are separate.

## What can finite readings exclude?

For a trial b form the Gaussian score with vectors from the same
local label across a level. Let o be the mean of the two electric
opening reports, c the closing report, and z now the measured
ring combination. A filter w, computed from contrasts and
transactions only, predicts \(Bz\) using the reference Loom
response. Put
\[
 A=w^T(o+f-c),\quad D=w^TBz,\quad v=6\|w\|^2,\quad
 u=(39/25)\|B^Tw\|^2,\quad
 Z=(A-bD)/\sqrt{v+ub^2}.
\]
At the true b this is standard normal for any such filter, even
if the filter predicts the wrong mean. The nonnegative score
\(E_b=\exp(\lambda Z-\lambda^2/2)\) has mean one, with
\(\lambda=\|w\|^2(1/3-b)/(2\sqrt{v+ub^2})\). This points the
comparison toward the declared reference. A meter-only check
uses the observed \(o+f-c\) for w and tests with the previous
closing and next opening. The known initial zero removes one
variance contribution. The filter strength there subtracts its
expected noise power and clips at zero.

For the other measurement put
\(x=C^T(c_i+o_{i+1})/4\), \(y_j=D_{i+1,j}\overline{D_{i,j}}\)
using the noisy traces. Take u and a here to be the reference
predictions for \(r/2\) and \(\Re(y\exp(iu/3))\). For each
settlement form
\[
 R(d)=\tfrac1{36}\sum_j a_j\sin((d-1/3)u_j)
             \Im(y_j\exp(i d x_j)).
\]
At the true d, conjugate both trace errors in their real-mean
frames and negate the centred electric errors together. This
preserves the distribution and reverses R, including when
corners share seams. Hence \(\exp R/\cosh R\) has expectation
one. Multiply across independent settlements to get \(E_d\).
One-meter controls change x to half a single measured circulation.
In the meter-only check use this latter x and replace the filter
a by the sine of the other circulation divided by six, with
u = 1. The other circulation is independent of the phase errors
in this check.

The kick and turn use some of the same readings. Average
\(E=(E_b+E_d)/2\). Multiply E across intervals of one parity,
whose errors are disjoint given the contrast and transaction
records. Average the two parity products. This final score
has expectation one at the true sequence. The probability
of exceeding L there is at most \(1/L\). Lower bounding it
over a whole class therefore tests that class without a count
of parameter values. The reported log threshold is
\(\log(32/0.05)=6.462\), allowing for 32 choices of filters
and checks. This is a retrospective comparison on an archive
used in earlier studies. That allowance covers the stated
family and provides no protection against all future reuse.

## Continuous nuisance parameters

The [calculation](product_clock.py) covers every \(b>0\) and
\(0<d\le1\), also testing an upper bound of two. On a drift
cell use the minimum of the two endpoint values of R minus
the interpolation bound \((\Delta d)^2\sup|R''|/8\).
The sine product is a difference of two cosines with frequencies
\(x\pm u\), giving the absolute second derivative bound. The log
turn score increases with R. In each bin of
\(p=\log(9bd)\), the product and drift endpoints give lower
and upper bounds on b. The log kick score is a quadratic over
\(v+ub^2\). Its derivative has at most one positive minimum.
Check the two half-lines separately, retaining the larger lower
bound. Minimize the combined log score over drift cells.
Integration of the Gaussian likelihood over a prior on b or d
is unnecessary.

For a lower bound g on the decrease of the log optical step,
require \(p_i-p_{i+1}\ge2g\) at every interval. Bins of width
s with indices j then k can satisfy this only when
\((j+1-k)s\ge2g\). Keep both infinite tails. Minimize a weighted
sum of even and odd log scores along all such bin paths by
retaining the least predecessor cost. To bound the log of the
average of two exponentials with log scores A and B use
\[
  wA+(1-w)B-w\log w-(1-w)\log(1-w)-\log 2.
\]
This holds for every \(0\le w\le1\). Take the best lower bound
over 21 equally spaced weights on the same statistic. Reverse the
bins to test contraction. The steady entry tests nonincreasing
optical periods, including exact equality. Use 1,024 drift cells
and s = 0.005 on the main panel. The calculation is floating
point with outward margins, with a finer comparison, a second
implementation of the filters, direct point evaluations and
[exhaustive small bin checks](test_product_clock.py).
