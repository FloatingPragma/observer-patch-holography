# Can the meters time a turn with unknown trace heights?

**2a · Yes for a class of delays at the write scale.** On
the four L2 settlements, 57,996 consecutive doublet pairs
separate the specified turn from omitting the contribution
of the latest transfer. They also constrain a lag in using
the electric reading. The clock calibration remains ambiguous.
Only measurements, transfers and detector orientation enter.

**2b · Agreement.** Use the [same deliveries](manifest.json)
to observers 0 and 319, and 0 and 79 on L1. The labels order
each home’s active writes. Copies of a shared loop count
once. Below we explicitly test an additional meaning of
these labels as equal proper periods of a comoving family.

[Plan and follow-ups](PHASE_STEP_PLAN.md) · [Rotation test](phase_step.py)
· [Results](phase_step.json) · [Independent checks](test_phase_step.py)
· [Response to fresh choices](PHASE_COPIES.md) · [Range consequence](PHASE_RADIUS.md)

## The phase test

Let \(b_t\) be the recorded complex doublet trace at one
corner and \(r_t\) the noiseless signed electric circulation
after the current kick. At a drift d the two-block
[determinant identity](DRIFT_TEST.md) gives

\[
 E[b_{t+1}]\overline{E[b_t]}e^{i d r_t/2}\in\mathbb R.
\]

Condition on the recorded contrast settings and load
transactions. The two real heights after phase removal
can vary arbitrarily, even in sign. Replacing \(r_t\)
by a closing measurement c adds centred Gaussian phase
error. The next opening average o independently measures
the same circulation. At the correct d the following
quantity has a symmetric distribution about zero

\[
 \sin(o_t/6)\Im\{b_{t+1}\overline{b_t}e^{i d c_t/2}\}.
\]

Indeed, hold the selector meter fixed, negate the centred
electric errors and conjugate both independent circular
trace errors in their respective real-mean frames. This
preserves the law and negates the result. Reverse the
two meter roles for a second comparison. Zero initial
electric signal is part of the preparation.

Use these further timing alternatives, each with
\(d=1/3\). The reference value of each fraction is zero.

* For a one-write lag fraction l replace \(c_t\) by
  \((1-l)c_t+l c_{t-1}\). Use
  \(\sin((o_t-o_{t-1})/6)\) as selector. Swap the
  two meters as above.
* For a missing fraction l of the latest transfer use
  \((c_t+o_t)/2-lJ_t\), with \(J_t\) the signed
  circulation of current gains. Use \(J_t\) as selector.
  This changes the effect on the turn while keeping
  the electric readings. In a control retain only
  centred odd choices on contacts that are last at
  both ends, each with amplitude one half. This
  smaller comparison is inconclusive.

## Error control across all the shared edges

Sum the signed quantities across corners at each label
within a settlement. This handles dependence on all
shared seams. Keep the even and odd starting labels
separate. Within a parity the sums Y use disjoint pairs
of trace errors and disjoint sets of electric errors,
including in the lag comparison. Conditional on their
magnitudes the nonzero sums have independent fair signs.

For each channel and parity compute
\(Z=|\sum Y|/\sqrt{\sum Y^2}\), using zero on a zero
denominator. The fair-sign exponential bound gives
\(2e^{-Z^2/2}\). Use the largest Z and multiply by the
number of comparisons, four for drift or lag and two
for the other tests. This allows dependence across them.

For a continuous parameter range partition it into 1,200
cells. A summand has form \(\Im(z\exp(i x p))\) at parameter
p. On each cell of half width h, bound a sum's deviation
from centre by h times its absolute derivative there plus
\(h^2\sum |z|x^2/2\) and a numerical allowance of
\(10^{-7}\). Subtract the resulting absolute errors from
the numerator and add their Euclidean norm to the
denominator. Remove a cell only when it fails everywhere.

| L2 test | Separate 95% outer set, rounded out | Upper tail for the specified rival |
| --- | --- | ---: |
| Drift in [−1,1] | [−1,−0.765] or [0.2716,0.5667] or [0.820,1] | Zero drift, 3.42 × 10⁻¹⁵ |
| Delayed fraction | [0,0.6475] | Complete delay, 0.01023 |
| Missing current transfer fraction | [0,0.385] | Complete omission, 0.00000487 |
| Only the last odd appointments | [0,1] | Complete omission, 1 |

With a four-way allowance the first two fractions are
bounded by 0.9075 and 0.4859 respectively. The reference
third is allowed in the drift test. Doubling it gives
0.03059 on its own. Large and reversed drift alternatives
survive. For home 0 alone the drift test allows zero.
The missing-transfer comparison on the early and late
records gives upper tails of 0.00547 and 0.00177. These
tests can resolve a term in a turn. They provide no
independent standard of physical travel time.

The [neighbouring-label test](DRIFT_CLOCK.md#can-the-same-meters-distinguish-reversed-drift)
pools both electric meters at a time and uses the other
parity to weight them. On the same four L2 settlements
it separates forward and reversed immediate drift.
Without the longest settlement the direction stays open.

## How an optical step would change with expansion

Suppose the observed response has the description of a
four-dimensional gauge field in a comoving frame with a
fixed canonical calibration. In conformal coordinates the
quadratic gauge action has a volume factor \(a^4\) and two
inverse metrics giving \(a^{-4}\). The scale factors cancel.
See [Giovannini on conformal time and gauge fields](https://ned.ipac.caltech.edu/level5/Sept03/Giovannini/Giovan5_2.html).
This motivates a test of a possible correspondence. It
does not derive a four-dimensional gauge field on Loom.

In a flat expanding slicing give successive active writes
equal proper intervals T. With \(\gamma=HT\), the increment
of conformal time in the interval starting at index i is
proportional to \(e^{-\gamma i}\), taking i zero at the
opening. Test a kick proportional to that interval with
arbitrary common initial gain k. This adds assumptions of
a fixed comoving spatial scale, comparable origins, fixed
meter response, a force sampled in the same step and no
evolution of the coupling or normalization. A surface
meter or a changing physical apparatus can behave differently.
The [earlier test](EXPANSION.md) fixed optical spacing and
asked how the hand would change. This test fixes proper
spacing and asks how the field meter would change.

## An electric comparison independent of the opening gain

Use the [raw increment comparison](EXPANSION.md#an-electric-comparison-without-link-replay)
through every label with a following opening. Take the
matrix B there with ring weights \(6/\deg\), excluding
the kick coefficient. The closings choose the weights.
The next opening averages and loop measurements supply
the outcomes. Sum independent settlements at matching
local indices, using only histories which cover each
index. The design contains the settings, closings and
recorded gains. The testing errors remain independent of
those variables in the specified instrument.

Use the measured per-index contrasts a,b, electric covariance
V and loop variances U in the linked derivation. Project on
a constant and a linear ramp with matrix M. Let
\(A=Ma,\ P=M\operatorname{diag}(b),\ Q=M\operatorname{diag}(\sqrt U)\),
\(V_0=MVM^\top\), and \(f_i=e^{-\gamma i}\). At the
true parameters the following statistic is chi-squared
with two degrees of freedom

\[
 (A-kPf)^\top[V_0+k^2 Q\operatorname{diag}(f^2)Q^\top]^{-1}
 (A-kPf).
\]

For a point comparison minimize over all nonnegative k,
including zero and the limiting value at infinity, using
the real stationary points of the rational function.
This gives an upper tail bound for that rate.

**Continuous rates.** Search −0.05 through 4. In each
rate interval bound f between vectors l and u. Use the
larger covariance with \(U_*=Q\operatorname{diag}(u^2)Q^\top\)
and replace f in the contrast by \((l+u)/2\). For
\(W U_*W^\top=I\), enlarge the square root of the
acceptance threshold by
\(\|\,|WP|(u-l)/2\,\|_2+10^{-8}\).
This covers every k since the covariance dominates
\(k^2 U_*\). After clearing the positive determinant,
rejection reduces to positivity of a quartic. Map the
rescaled gain to the unit interval by \(x=k'/(1+k')\)
and multiply by \((1-x)^4\). Subdivide the Bernstein
coefficients at midpoints. Require each lower bound
above \(10^{-10}\). Bisect unresolved rate cells,
retaining them if they reach the resolution limit.
The [calculation](phase_optical.py) uses floating point.
A [separate calculation](test_phase_step.py) uses a
tridiagonal solve and numerical minimization on a log
gain scale to check profiles and sampled exclusions.

| [Records](phase_optical.json) | 95% outer set for log growth per period |
| --- | --- |
| L2 all, 358 intervals | [−0.003370,0.001984] |
| Swap the electric meters | [−0.003882,0.001435] |
| Omit L2-6093 | [−0.009473,0.003388] |
| Through 24 only | [−0.043360,0.012452] |
| Home 0 edges only | [−0.05,0.032227] or [0.349609,4] |
| L1 all | [−0.05,0.043946] |

On L2 the steady value gives 0.586 at an estimated
gain of 0.3353. The [trial chart](DIAMOND_SKY.md) with
growth 11/9 in 13 periods gives 92.41 even after varying
the gain. The [direct modular rate](MODULAR_CLOCK.md)
of 3.00455 gives 144.67. A rate of 0.0001 gives 0.733.
Both a steady scale and slow growth remain possible.
The test leaves any rates outside the search and other
conversions open. The paired-clock proposition in the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
still needs balanced optical directions, identification of
the limiting current clock, rate consistency or free fall,
and a positive growth comparison.
