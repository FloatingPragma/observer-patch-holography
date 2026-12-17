# Which colour comparisons could time expansion?

**2a · The measured comparison.** P selects one spatial combination
of eleven home taps using only its ten unmarked terminal count rows.
On separate signed comparisons at stops 7 and 8, P and Q each recover
a prompt-normalized magnitude of **.14685**. The selected profile
cancels the ten launch means at P to within \(10^{-8}\).
The decisive test addresses *every* fixed complex profile on those homes.

**2b · The inferred constraint.** Any such profile satisfying the
direct expanding clock's required comparisons to launch must have
normalized magnitude greater than .105 at 7 to 8. On the same
proposed optical line it would have to be below .101.
This excludes the transfer of this finite prompt standard to that
weight-one optical response on this release. Expansion of a geometry
inferred by a different optical instrument remains open.

[Replay](rail_growth.py) · [Evidence](rail_growth.json) ·
[Independent checks](test_rail_growth.py) · [Finite implications](RailGrowth.lean)

## One release, separate shots

Use the [one-positive G preparation](rail_motion.md) on
\(\mathrm{GABCDEHJKLF}\), with ten vacancies, fixed exterior,
no internal flux at launch, repeated contact order and identical
transport of the two colour tags. These are simulated follow-ups on
Reciprocal Seam v4, release `20261203-electric-seams-v1`, seed
2026120202, Level 202 at radius 3000. Run manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
G is 1597177767. The terminal readers P and Q use
1597177765–1597177786 and 1597177412–1597177456 respectively.
Use fresh unmonitored replicas and the corresponding stopped
quadrature challenges. The [angular records](rail_match.json)
match the eleven stops on replicas. The [clock calibration](rail_clock.md)
uses the fixed G reference on the rank 1,8 pair and its given phase
lift. A common trigger links replicas. Each panel sets its own origin.

There are three distinct inputs.

* The ten rows of \(\widehat P\) give the eleven unmarked home
  frequencies at stops 1 through 10 in that order. The calibrated
  third-write bins in [the terminal trials](rail_signals.json) give
  simultaneous entry error below .00022857, hence operator error
  below .002398 using the Frobenius norm. Reuse the .0005 allowance
  for the frequencies and the .00147412 allowance for
  [the match](rail_match.json), including the clock. The joint
  sampling failure is below .001975.
* Use [the two terminal quadratures](rail_interference.json) after
  the ten individual colour reversals at 7 with readout at 8.
  These are calculated signed means with required input error
  \(2\,10^{-11}\). The first test needs no reconstructed dynamics.
* A second test uses the [inferred return](rail_transfer.md)
  on the same registration to predict a comparison at 1 to 2.
  It reuses some of the quadratures from the first test.

## A finite prompt makes a sharp prediction

Let \(f\ne0\) be a fixed complex profile across the homes, with
\(\|f\|_2=1\) by convention. Let \(F=\operatorname{diag}(f)\),
\(v_n=U^{-n}FU^n|G\rangle\), and \(K_{ji}=\langle v_j,v_i\rangle\).
This notation encodes the linear combinations of site comparisons
available from separate trials in the [paired test](rail_transfer.md#does-a-single-home-give-the-optical-clock).
A real profile can be scored by summing products of the signed
reversal and terminal home reports with the indicated coefficients.
Complex weights mean combining both quadratures. No arbitrary
coherent physical operation is presumed.

The measured prompt for this combination is
\(P_n^{\rm prompt}=\|v_n\|^2=\sum_x p_n(x)|f_x|^2\). If any
prompt vanishes, the nonzero current fails. Write
\(C_{ji}=|K_{ji}|/(\|v_j\|\|v_i\|)\). Allow an arbitrary complex
gain at each mark. Assuming the prompt calibrates its squared
modulus in one common unit, the proposed weight-one current
requires \(C_{ji}d_{ij}^2\) constant for every pair of optical
dates at separation \(d_{ij}\). The prompt calibration is a
physical hypothesis. No singular continuum coincidence enters.

Set \(r=e^{-2\pi\Delta s}\) for one step on the chosen modular
reference. The [three-step bound](rail_branch.json) gives
\(r<.563\). On the expanding half-line in units of the initial
distance to the optical tip, \(d_{ij}=r^i-r^j\) for \(i<j\).
Cauchy's inequality at 9 to 10 yields
\[
 C_{ji}\le B_{ij}=(d_{9,10}/d_{ij})^2.
\]
In particular \(C_{87}\le r^4<.101\). The sharp launch makes
\(v_0\) parallel to G. Thus
\[
 |(Pf)_n|=\|v_n\| C_{n0}\le B_{0n},\qquad
 \|Pf\|\le\sqrt{\sum_{n=1}^{10}B_{0n}^2}<.000041.
\]
These requirements are consequences of the proposed reading.
Neither is used to choose the measured matrices.

## A direct test at 7 to 8

For initial reversal at home \(x\) and terminal home \(y\),
let \(Z_{yx}\) denote the complex signed report. Set
\(X_{yx}=(p_8(y)-Z_{yx})/2\). The G
column is the unmarked row minus the sum of the other columns.
Then \(K_{87}=f^*Xf\). The matrix \(D\) is diagonal with the
mean of the two home probability rows at 7 and 8. Applying the
angular inverse to the input means gives entry errors below
\(4\,10^{-10}\) on the single real components. The missing
column costs at most 14 times this after adding all ten complex
errors. Including both matrices the operator error is below
\(10^{-7}\). Each panel gives
\[
 \operatorname{Re}((12+5i)\widehat X/13)
 -.105\widehat D+300\widehat P^*\widehat P>.00217 I .
\]
Here the real part is Hermitian. The multiplier has unit modulus
and was selected for this certificate. Every pivot after subtracting
the stated lower bound is strictly positive under 128-bit interval
elimination. The tests independently check by Hermitian diagonalization.

If the ten launch conditions held, the penalty plus errors would
be below \(300(.002398+.000041)^2+10^{-7}<.00217\).
Therefore \(|K_{87}|>.105 f^*Df\). Since \(f^*Df\) bounds
the geometric mean of the prompts from above, \(C_{87}>.105\).
This contradicts the direct expanding clock on the assumed reader.

For a reproducible positive reading take the real null direction
of P's ten frequency rows, with positive G entry. Round the unit
vector to nine places and normalize once more. P and Q independently
give \(K_{87}=.01416478-.00482171i\) to eight places, or
\(C_{87}=.14685\) to five. Their ten central launch vectors have
norms below \(10^{-8}\) and .000101 respectively. The count errors
leave exact launch cancellation unresolved. The inequality covers
that possibility too.

## Rates, gains and interval alternatives

Use the return to form \(Y_{yx}=\overline{(U^2)_{yG}}U_{yx}U_{xG}\)
at 1 to 2. Basis and common phases cancel. An operator error
\(\eta\) on the return gives pairing error at most
\((1+\eta)^4-1<.000232\) by expanding the four factors.
With the same elimination check both panels give
\[
 -\operatorname{Im}\widehat Y+200\widehat P^*\widehat P>.02971 I .
\]
Let \(A=\sqrt{\sum B_{0n}^2}\). A possible reading thus requires
\[
 B_{12}\ \ge\ .02971-.000232-200(A+.002398)^2.
\]
Extend the test to bounded intervals by using
\(t_n=-r^n/(1+cr^n)\) with increasing optical dates. Allow a
relative mismatch \(\Gamma\) by bounding each
\(C_{ji}d_{ij}^2/(C_{10,9}d_{9,10}^2)\) by \(\Gamma\), multiplying
every \(B_{ij}\) above by this factor. The following are separate
joint ranges of parameters.

| \(r\) at most | \(c\) at most | \(\Gamma\) at most | Lower bound required | Upper bound allowed |
| --- | --- | --- | --- | --- |
| .563 | 0 | 1 | .02828 | .000102 |
| .755 | 0 | 1 | .01198 | .01115 |
| .563 | 0 | 149 | .01545 | .01519 |
| .563 | 4 | 1 | .00719 | .00517 |

The worst bounds occur at the given endpoints. For each ratio
\(d_{9,10}/d_{ij}\) the term due to \(c\) is
\((1+cr^i)(1+cr^j)/((1+cr^9)(1+cr^{10}))\), increasing in \(c\).
At \(c=0\) the unsquared ratios for the launch are
\(r^9/(1+\cdots+r^{n-1})\). Their log derivatives with respect to
\(\log r\) are at least \(9-9/2\) by pairing opposite powers.
The ratio at 1 to 2 is \(r^8\). The two final denominator terms for
\(c\le4,r\le.563\) subtract at most \(4(9r^9+10r^{10})<1\).
Thus the ratios increase in \(r\) throughout each tested range.
A fitted expanding rate under the common prompt would have to
be below 48.93 percent of the direct rate. Existence of a fit
there is unresolved.

## Two ways the test can fail

A binary aperture containing G gives distance from launch
proportional to the inverse fourth root of the terminal occupation.
Choosing GBDK after examining the counts gives first fractions
.82667 and .82666 on the proposed four stops 0,3,6,9, consistent
with [the expanding target](rail_branch.md). But the second
fraction is below .7691 and the first above .8251 at both
receivers after errors. The optical order is reversed.

There is a shorter test **without a prompt assumption** for
nonnegative apertures with unit maximum at G. Allow a different
one at each mark. In the basis with positive launch overlaps,
the negative timelike phase law requires pairwise negative inner
products among the subsequent unit responses \(w_n\).
Set \(a_n=\langle G,w_n\rangle\). Each \(a_n^2\ge p_n(G)\)
since the aperture squares are bounded by the aperture. For
\(S=\sum a_n^2\) one has
\(S^2\le\|\sum a_nw_n\|^2\le S\), by Cauchy and the signs.
Yet the first four G probabilities sum to more than 1.0074 after
errors. This excludes the ordered current even with arbitrary
mark gains in this smaller positive class.

The independent positive control constructs a finite Gram matrix
on the proposed expanding dates with unit prompts and off-diagonal
entries \(-B_{ij}/4\). Its least eigenvalue exceeds .6. Positivity
alone permits these dates. The observed G comparisons do the
discriminating work. Multiple coherent profiles, nonlocal filters,
another temporal resolution or the separate prepared colour paths
require their own matched calibration. No argument here converts
a field write to proper seconds.

## Replay from the repository root

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m "$m.rail_growth" | cmp - "$k/rail_growth.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider "$k/test_rail_growth.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailGrowth.lean")
```
