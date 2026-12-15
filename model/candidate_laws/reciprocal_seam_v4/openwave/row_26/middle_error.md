# How precisely do the two clock means determine attraction?

**A small difference of means bounds the mean extra attraction away from
the two outer edges of the survey.** The bounds below are sharp under
the two local signs alone. They use the clock weights, which differ from
the weights for volume counts.

[Exact enclosures](middle_error.json) · [Calculation](middle_error.py) · [Checks and endpoint control](test_middle_error.py)

## 2b · What the clock records imply

Use the [stationary clock comparison](middle_clock.md) of Inner, Middle
and Outer at \((u,w,v)=(1/4,3/8,1/2)\) in horizon units. In the common
spherical metric with radial coefficient \(1/F\) and lapse N, take the
first right response at fixed areal radius r about \(N^2=F=q^2=1-r^2\).
Write \(n=δ\log(N/N_w),\ m=-rδF/2,\ C=1/(r q^2)\).
The extra inward acceleration of a body released at rest is
\(D/r^2=q^2 n'+2m/q^2\) on its own proper clock.

Let A,B be the two normalized means of \(R=n+(C+10)m\) on
\([u,w],[w,v]\), each weighted by \(p=1/[q^2(1+10/C)]\).
Assume the [local entropy signs](three_rims.md) at rest and radial
speed 3/5 on this same exterior. They give
\(m'≥0,\ 25m'+9(D-m)/r≥0\).
Set \(L=10+C(w)=2162/165,\ T_0=(A+B)/(2L),\ ε=B-A\).
For the trimmed interval \([a,b]\) define
\[
 Z=1/a-1/b,\qquad J=Z^{-1}\int_a^b D(r)\,dr/r^2.
\]
Thus the mean extra inward acceleration over that interval is \(J/(ab)\).

| Interior interval | \(m(r)-T_0\) everywhere inside | \(J-T_0\) |
|---|---:|---:|
| 9/32…15/32 | [−1.164, .731] ε | [−8.310, 2.480] ε |
| 5/16…7/16 | [−.484, .363] ε | [−5.039, 1.943] ε |

Here ε is the gap of the **true** clock means and must be nonnegative.
For uncertain readings take extrema of each affine limit over the
admissible A,B with B ≥ A. A common additive clock error shifts the
centre by that error divided by L. An independent source strength
must be compared with the inferred interval. No measured v4 clock
means or area gain enter the table.

## Proof and sharpness

Put \(γ=16/9,\ τ=10-γ C>0\). Direct differentiation gives
\[
 dR=dP+dQ,\quad dP=τm'\,dr,\quad
 dQ=C[(1+γ)m'+(D-m)/r]\,dr .
\]
Both measures are positive. Let K be the fraction of the left band's
weight below r on the left, and the fraction of the right band's weight
above r on the right. Integrating the means from Middle gives
\[
 ε=\int K\,dR,\qquad m(w)-T_0=\int s K\,dR,
 \quad s=\begin{cases}1/(2L)&r<w,\\-1/(2L)&r>w.\end{cases}
\]
For m use \(dm=dP/τ\) and monotonicity. For release, integrate by parts
using \(q^2 dQ=(1+γ)dm/r+(D-m)dr/r^2\). Then
\[
 Z[J-m(w)]=\int_a^b q^2 dQ-
 \int_a^b (1/e+γ/r)\,dP/τ,
\]
where e=a on the left and b on the right.

Relative to the positive weights \(K\,dP,K\,dQ\), the coefficients of
\(J-T_0\) outside the trim are s. Inside they are respectively
\(s-(1/e+γ/r)/(Z Kτ)\) and \(s+q^2/(Z K)\).
For \(m(a)-T_0\) subtract \(1/(Kτ)\) from s on the inner left for dP.
For \(m(b)-T_0\) add it on the inner right. All other coefficients
are s. Take the extreme coefficients and multiply by ε. Each limit can
be approached by concentrating just one of the two measures in a smooth
narrow bump. Recover m by integration with the indicated middle value,
then R and n. This construction respects both signs and the clock origin.

The added magnitudes peak at a or b. On the left K and τ increase.
On the right \(-K'/K>6\) by bounding the two factors in the denominator
of p separately. This dominates \(τ'/τ+1/r\) and \(2r/q^2\).
The calculation encloses K using 40 terms of the geometric expansion
of \(1/Y\), \(Y=1/p\), about 4. Since \(|1-Y/4|<3/8\), the pointwise
error is below \((2/5)(3/8)^{40}\). All integrals and comparisons
in the enclosure use rational arithmetic.

For ε positive there is no such finite bound on the untrimmed mean.
A positive dQ bump approaching u has vanishing weight K there while
\(q^2\) stays positive. Rescale to the same gap. An interior bump of
decreasing width likewise evades a pointwise bound on D. The
[tests](test_middle_error.py) integrate the two clock contributions
and the release directly on smooth profiles.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.middle_error"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_middle_error"
~~~
