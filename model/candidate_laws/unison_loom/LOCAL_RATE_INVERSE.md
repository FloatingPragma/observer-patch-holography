# How many local periods can the reports identify?

**2a · A period and an interaction strength can be
distinguished separately at each corner**, under the
local action and interpolation below. The complex
triplet trace alone suffices in the sense of local
identifiability. The complex doublet trace misses
one direction. The electric reading at home 0 on
seam 1 supplies it. This holds on each of the first
three increments of all eight [settlements](LOCAL_RATE.md).

Identifiability means that sufficiently close parameters
give different measurement probabilities. One noisy
sample per setting gives poor precision for separate
local periods. The [source experiment](LOCAL_RATE_SOURCE.md)
pools the response to one measured contrast.

[Action derivatives](local_rate.py) · [Interval calculation](local_rate_rank.py)
· [Full minors](local_rate_rank.json) · [Lean implications](LocalRate.lean)
· [Independent controls](test_local_rate.py)

## 1 · Vary one step without moving the transfers

Use the [action](ACTION.md) on the measured pulse and
load ledger. At a chosen write keep the earlier inputs
fixed. Let \(U_e,E_e\) denote the transports and momenta
reconstructed by the prior recurrence. Let \(V_f\)
be the return loss divided by area at corner f and
\(Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)\).
Perturb each potential term and each inverse kinetic
term independently by positive factors b and d,
normalized to one. With the recorded gain \(J_e\),
\[
 Q_e=E_e+J_eY-\tfrac13\sum_{f\sim e} b_f\nabla_e V_f,\qquad
 U'_e=U_e\exp(d_e Q_e/3).
\]
Keep the two detector calibrations. The electric
closing has central mean \(\Im\operatorname{tr}_3 Q_e\).
The next loop detector has the real and imaginary
parts of both block traces of the ordered product of
the new links. The next loop is read before that
write's kick. No additional evolution at the seal
is used.

Let F count corners and L count seams. A spherical
triangulation has \(L=3F-6\) by Euler's relation and
triangle incidence. Thus the number \(F+L\) of
adjustable weights is **six less** than the \(4F\)
real means. This count alone would not imply rank.

| Sphere | F | L | Independent weights | Next real means | Verified rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| L1 | 42 | 120 | 162 | 168 | 162 |
| L2 | 162 | 480 | 642 | 648 | 642 |

### Why the inverse exists

For each of the 24 cases take a square minor of the
Jacobian of next loop means. Numerical pivoting proposes
six rows to omit. The [certificate](local_rate_rank.json)
gives these zero-based indices and the enclosed determinant.
Order corners by label, with real and imaginary triplet
then real and imaginary doublet. The columns are b
then d in address order.

At 224 bits, use exact binary input readings, square
roots for the twelve generators and matrix ball arithmetic
through the chosen update. The derivative with respect
to a potential weight is obtained from the upper right
block of
\[
 \exp\begin{pmatrix}Q/3&-\nabla_e V_f/9\\0&Q/3\end{pmatrix}.
\]
The derivative with respect to its own drift weight
is \(U'_e Q_e/3\). Reverse a step by adjoint. Apply
the product rule inside each trace. Every selected
determinant enclosure excludes zero. Its magnitude
depends on dimension and units. It gives no useful
estimate of the statistical error by itself.

The maps are real analytic. The inverse function
theorem on those rows gives a local decoder. Jointly
for three increments the derivative is block lower
triangular because later transfers do not change
earlier reports under this preparation. The product
of the three selected determinants is nonzero. There
is no claim of global injectivity or a radius of
uniqueness. The [formal result](LocalRate.lean)
checks the local inverse implication given an invertible
strict derivative. The numerical enclosures and
identification of that derivative are separate.

## 2a · A common gauge factor

Write the relative period at a corner as h, with
the reference step \(1/3\), and the local gauge
normalization as m. Adopt the [common action weight](PRODUCT_CLOCK.md)
and for neighbouring corners f and g take
\[
 b_f=h_fm_f,\qquad r_f=h_f/m_f,\qquad d_{fg}=(r_f+r_g)/2 .
\]
This is an interpolation assumption. The three
seams of any triangle give
\(r_f=d_{fg}+d_{fk}-d_{gk}\). Check agreement on
all triangles sharing f. If the interpolation holds,
\(h_f=\sqrt{b_f r_f}\) and \(m_f=\sqrt{b_f/r_f}\).
Thus variation of the common normalization cannot
hide a variation of the relative period in this
neighbourhood. Independent multipliers for the two
terms would remove this conclusion.

### Can a single trace suffice?

For each corner separate \(T_f=\operatorname{tr}_3 W_f\)
and \(D_f=\operatorname{tr}_2 W_f\), with the recorded
orientation of the loop W. Restrict the Jacobian to
\(2F\) variables b and r using the seam average.
[Two further determinants](local_rate_trace.json)
exclude zero for each of these square selections.

* Both real components of T at every corner.
* Both real components of D at every corner, replacing
  the real part at corner 0 by the central electric
  closing on the lowest numbered seam at home 0.

The [calculation](local_rate_trace.py) extracts the
central derivative for b from
\(3\Im\operatorname{tr}_3 (U'^\dagger\partial_b U')\).
Cyclicity of trace in the derivative of the exponential
gives \(\Im\operatorname{tr}_3 \partial_b Q\).
The electric derivative for r vanishes.

Why is one extra number necessary for D alone?
Choose orientation signs s so the signed seam
incidence C has \(Cs=0\). All the D means are
nonzero in the enclosures. Since the trace of a
special unitary two by two matrix is real,
\(D_f/\overline{D_f}=\det_2 W_f\).
Each seam occurs with opposite orientations, hence
\[
 \prod_f (D_f/\overline{D_f})^{s_f}=1 .
\]
Fix all D except the real part at 0. The imaginary
part there excludes zero in each check. Therefore
the relation fixes the missing real part too. The
electric coordinate in the second square selection
can vary in an open interval while all D stay fixed.
The inverse derivative gives
\(\partial h_0=(\partial b_0+\partial r_0)/2\) at the
nominal setting. It excludes zero in all 24 cases.
This proves that the missing direction changes a
period. One additional real mean is necessary and
sufficient for a regular local inverse starting from
D, on this single-step comparison. Both square
selections meet the dimension lower bound.

A [second solver](local_rate_twin.py) follows this
family numerically at write 3. On L2-6093 it raises
the closing mean on seam 1 by 0.00003989 and the
relative period at corner 0 by 0.0004189. Every
doublet component agrees within \(10^{-10}\).
The largest triplet component change is 0.000135.
The full triplet and closing separation is only
0.000421 in combined noise units. [All eight controls](local_rate_twin.json)
use calculated nearby settings. The archived history
provides the reference readings.

## What do the actual samples resolve?

Hold earlier increments at the Loom values. Let K
be the Jacobian for one increment. Take orthonormal
vectors perpendicular to its columns and project the
observed residual divided by \(\sqrt3\) onto them.
The six such contrasts of the next loops have zero
first derivative with respect to every weight. Under
the nominal Gaussian detector, given the preparation
and ledger, each is a standard normal. The means and
derivative use no fit to those readings.

| Reports and terms allowed to vary | Sum of squares | Degrees of freedom | Upper tail |
| --- | ---: | ---: | ---: |
| Loops, independent weights | 125.73 | 144 | 0.861 |
| Loops, period and normalization | 4795.03 | 4896 | 0.846 |
| Loops and electric closing, independent weights | 7551.59 | 7344 | 0.044 |

The last check shows a mild excess. Its L2 subset
has upper tail 0.060. These three diagnostics reuse
observations. Read them separately.

For an individual weight in a simultaneous linearized
fit, the standard error is the square root of the
corresponding diagonal of \(3(K^\top K)^{-1}\).
With loops alone even the smallest error over the 24
cases is 26.86 for independent weights. In the paired
model the smallest is 1.32 in log period or log
normalization. On L2 the median over the paired
parameters ranges from 4.30 to 18.72 across increments.
These are local sensitivity estimates. The errors are
far too large to use a linear approximation over such
a range. A map of precise local times cannot be read
from these single samples.

[Projections](local_rate_checks.py) · [All steps and errors](local_rate_checks.json)
· [Pooling a proposed response](LOCAL_RATE_SOURCE.md)
