# Does a measured impulse turn the next loop?

**2a · Observer measurements.** At write 2 the loop reports distinguish
the specified drift \(d=1/3\) from each of four alternatives **given
the first kick and full two-block response calibration**. A test using
only noisy electric reports for the kick, with arbitrary trace heights,
cannot distinguish any of them. The difference in sensitivity matters.

**2b · Agreement.** Use the first two active writes of each of the
[eight Loom settlements](manifest.json) in the matched inboxes of
home 0 and home 79 on L1 or 319 on L2. Each receiver can repeat
the comparison after delivery. One write is three local appointments
at the origin. A parameter in a link rotation has no proper-time
units from this test. The histories were previously examined, so
these are retrospective controls.

The [successive trace test](DRIFT_CLOCK.md) uses every pair of
consecutive reports. It can resolve the drift from the two
electric meters even with arbitrary signed trace heights.

[Calculation](drift_test.py) · [Receipts and results](drift_test.json)
· [Checks](test_drift.py) · [Impulse comparison](step.py)
· [Determinant phase](LAPSE.md) · [Calibration](ACTION.md)

## Replace just the drift

Let \(C_f\) traverse a ring in detector order, \(z\) be the first
opening contrast \(\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\),
\(s=1/3\), and \(e\) the true central electric signal after the
first kick. Define \(\phi_f=C_f^Tz,\ r_f=C_f^Te\). Vary only the
coefficient in \(U_2=U_1\exp(dE_1)\). The second opening loop
uses these links before the second kick. Its reported complex
two-dimensional block trace b has mean

\[
 \mu_f(d)=2w_f\exp[-i(\phi_f+d r_f)/2],\qquad -1\le w_f\le1 .
\]

Indeed the determinant of each doublet is the inverse triplet
determinant. Removing its half-phase leaves a special unitary
two-dimensional matrix with real trace. Reversing a seam reverses
its phase. No separate branch choice for the sign of \(w_f\) is
needed. Condition on the opening contrasts and transactions. They
determine admission of write 2 independently of all the detector
errors used below. At each ring the two trace quadratures have
independent Gaussian errors of variance three.

Use a reference \(d_*=1/3\). For each tested d use a comparison
\(d'=d_*\) except at \(d=d_*\), where \(d'=0\). The five values and
three comparisons below were chosen before computing their scores on
this menu. Use two-sided tests at \(0.05/15\) each for this pooled
family. The separate levels in the JSON are overlapping diagnostics.

| d | Positive signs out of 216 | Exact p | Predicted kick, unknown height z | Full trace z |
|---:|---:|---:|---:|---:|
| −1/3 | 114 | 0.4543 | 4.95 | 26.19 |
| 0 | 116 | 0.3074 | 2.89 | 13.62 |
| 1/6 | 124 | 0.0347 | 0.99 | 6.97 |
| 1/3 | 105 | 0.7338 | 1.58 | −0.96 |
| 2/3 | 99 | 0.2473 | 6.04 | 10.20 |

### 1. Electric readings alone for the kick

Greedily take rings in increasing corner order, skipping any sharing a
seam with those retained. This gives 12 per L1 and 42 per L2 settlement.
Let \(c=C_f^T\mathrm{close}_1\) and
\(o=C_f^T(\mathrm{lo}_2+\mathrm{hi}_2)/2\). Both measure \(r_f\)
with independent errors of variance \(3\deg f\). The second opening
average is independent of the opening difference. Count positive
values of

\[
 \operatorname{sgn}\sin((d-d')o)\,
 \Im\{b^2\exp[i(\phi_f+d c)]\}.
\]

At the tested d, condition also on o. Conjugating the phase-corrected
complex Gaussian and negating the centred closing error preserves
their law and reverses the sign. Ties have probability zero. Disjoint
seams give independent signs, so the count is exactly binomial with
probability one half. No force calculation or prediction of w enters.

**Power.** The estimated rejection probabilities under the full
reference range from 0.0021 to 0.0044 for the four rivals. Such small
power precludes reading the nulls as support. To compute these
diagnostics only, use the reference mean magnitude \(a=|\mu_f(d_*)|\)
and predicted r. Conditional on the selector, rotate the trace by
the tested half-phase. At phase error
\(\psi=((d-d_*)r+d(c-r))/2\), the mean product of its two quadrature
signs is
\(\mathrm{erf}(a\cos\psi/\sqrt6)\mathrm{erf}(a\sin\psi/\sqrt6)\).
Average over the closing error by 64-node Gaussian quadrature,
apply the selector sign, and convolve the resulting Bernoulli laws.
The p values in the table require no such prediction.

### 2. First kick supplied, arbitrary real heights

From the first contrasts, prescribed ports and actual first transfers
J, compute \(U_1\) and \(E_1=JY-\nabla V(U_1)/3\).
Use the central trace of \(E_1\) for e. Leave d free throughout.
This fixes r without using the trace outcomes. All 816 rings can
now be used since their trace errors are independent given the
design. Put \(R+iI=b\exp[i(\phi+d r)/2]\) componentwise and
\(W=R\sin((d-d')r)\). Under the tested hypothesis, conditional on R,

\[
 Z=\frac{W^TI}{\sqrt3\,\|W\|}\sim N(0,1).
\]

Only −1/3 and 2/3 are rejected here. The zero-drift p value is
0.00391, above the family cutoff. At 1/6 the estimated power given
the real components under the full reference is 0.382. The
orientation test still admits a different real height at each ring.

### 3. Full predicted two-block trace

Multiply the ordered two-block link matrices at each d using
the same first kick. This predicts both quadratures without
using the second traces. Set \(v=\mu(d')-\mu(d)\). The last
column is \(\Re[v^\dagger(b-\mu(d))]/(\sqrt3\|v\|)\), exactly
standard normal under the calibrated hypothesis. At 1/3 the
separate overall discrepancy \(\|b-\mu\|^2/3\) is 1670.25 for
1632 degrees of freedom, upper tail 0.250. This detector also
uses changes in height. Its discrimination extends only to the
specified response and alternatives.

**Exploratory interval.** After the grid comparison, invert the
last Gaussian test on \([-1,1]\) with a single fixed direction
\(v=\mu(1/3)-\mu(0)\). The nominal 95% outer set is
**[0.296875, 0.4296875]** pooled, [0.21875, 0.4765625] for L1 and
[0.296875, 0.453125] for L2. This is a separate model-based
calculation with no adjustment for the preceding analysis.
It says nothing about aliases outside that domain.

For the numerical enclosure take mesh width \(\Delta=1/128\).
Unitarity and the product rule bound each trace's second derivative
by \(M_f=2(\sum_{e\in f}\|E_{1,e}^{(2)}\|_{\rm op})^2\) using the
two-dimensional blocks. Thus the linear interpolation error for Z
is at most
\(\Delta^2\sum_f |v_f|M_f/(8\sqrt3\|v\|)\), below 0.002 pooled.
Keep the entire cell whenever the line segment between its endpoint
scores meets the normal acceptance interval widened by this bound
and \(10^{-7}\) for numerical slack. Arithmetic uses floating point.

These results concern a drift per local write under different
calibrations. The full comparison fixes the kick coefficient in
advance. It cannot establish equality of two unknown coefficients,
the hand's physical duration, or a common elapsed time.

~~~sh
python3 -B -m model.candidate_laws.unison_loom.drift_test
python3 -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_drift.py
~~~
