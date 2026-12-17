# One relative calibration determines the optical branch

**2a → 2b.** Suppose the [current magnitudes](rail_circle.md) give
projective optical dates matching an exponential on one fixed interval
clock. One more scalar, the fraction of the optical span elapsed at one
interior mark, fixes both endpoints of the optical interval in units of
that span. A signed comparison on the same prepared colour paths can
supply this fraction. A finite prompt calibration provides a second test.

[Replay](rail_branch.py) · [Receipt](rail_branch.json) ·
[Independent checks](test_rail_branch.py) · [Finite identities](RailBranch.lean)

## What the observers need

Keep the chart, clock orientation and agreement assumptions of
Proposition N.163 in the spacetime paper. Use the weight-one magnitude
law and the projective test of N.288. Let \(s\) be the clock parameter,
\(X=e^{-\kappa s}\), with \(\kappa>0\). Set \(s_0=0\) and
\(x=X_L\) at the last mark. The optical coordinate \(t\) is affine
in the light propagation comparison. Its unit and origin are free.
At one interior mark \(m\) obtain
\[
 z=\frac{t_m-t_0}{t_L-t_0},\qquad
 Z=\frac{z}{1-z}\frac{X_m-x}{1-X_m}.
\]
Two ways of measuring this one relative quantity are available.

* Under a common affine conversion, divide the signed lag read from
  profiles 0m by that from profiles 0L. Use N.289 on each pair,
  including the parity correction after taking \(-iA/B\). A common
  positive multiplier of the two profiles at a pair cancels.
* Calibrate a finite prompt response \(P_i=P_*g_i^2\) at the two
  endpoints with a shared aperture standard. For the off-diagonal
  law \(|K_{ij}|=g_i g_j/(t_i-t_j)^2\), the odds \(z/(1-z)\)
  equal \(\sqrt{|K_{mL}|/|K_{0m}|}(P_0/P_L)^{1/4}\).
  Only the relative calibration enters. An unknown change of the
  aperture width invalidates this test. The prompt response on
  these finite paths is the zero-lag product. No continuum
  coincidence value is assumed.

## A necessary and sufficient comparison

Choose units \(t_0=0,\ t_L=1\). The three specified values fix the
fractional linear map
\[
 t(X)=\frac{Z(1-X)}{Z-x+(1-Z)X}.
\]
The denominator has constant positive sign for every \(X>0\) exactly
when \(x\le Z\le1\). Outside this range the projective map can still
fit a finite sample, but it has a pole on the proposed full clock
domain. Inside this range the optical interval is
\[
 (a,b)=\left(\frac{-Z}{1-Z},\frac{Z}{Z-x}\right).
\]
The boundaries \(Z=1\) and \(Z=x\) respectively give a past and a
future half-line. The first is the expanding de Sitter branch.
Between these limits set \(c=(1-Z)/(Z-x)\). The
[interval clock](rail_expansion.md) has
\[
 \ell H(X)=\frac{1-cX}{1+cX},\qquad
 \ell H_0=\frac{2Z-1-x}{1-x}.
\]
Expansion begins at \(s=\log(c)/\kappa\) for the bounded interval.
In particular the same projective dates can describe a contracting
segment, an expanding segment or a transition between the two.
The freedom in mark gains absorbs the change in projective coordinate,
so some independent relative comparison is necessary in this class.

With errors included, \(Z\ge1-\epsilon>x\) implies
\(|1-\ell H|\le 2\epsilon/(1-x)\) from the initial mark forward on
the chart. A bounded interval sufficiently close to the half-line
remains possible at finite precision. The absolute radius requires
a proper time unit. Continuation beyond the recorded marks assumes
the same interval, clock action and signal law throughout.

## Two deliberately indistinguishable ideal magnitude tables

Use the two prepared 3,088-holder paths of
[the colour comparison](../../openwave/row_28/guide_current.md).
Holders 1542 through 1545 on each path supply the two terminal
quadratures on fresh copies with a shared phase reference.
These are computed v4 probabilities with a specified resolution.
The choices below test the inverse after design of the cases.
They are separate from the Level 202 G release.

Set the three optical sweep gaps to \(550,165,33\) or \(462,231,55\).
Both spans are 748. The two ideal cross ratios are \(D=7.8\).
For normalized dates \(u_i\) of the first pattern, set
\(\lambda=189/325,\ h_i=1+(\lambda-1)u_i\).
The second dates are \(\lambda u_i/h_i\). Apply gains
\(g_i=\lambda\) for the first pattern and
\(g_i=(\lambda/h_i)^2\) for the second by multiplying both profiles
of each pair by \(\sqrt{g_i g_j}\). These are supplied attenuations.
Direct substitution gives identical values of \(g_i g_j/(\pi n_{ij}^2)\)
for all six pairs in the two cases. The prompt standards use the
same endpoint gains at zero lag.

For the finite test take the magnitude of the ordered product averaged
with weights \(1/4,1/2,1/4\) at adjacent exposures about the chosen lag.
Keep the gains fixed in that average. Across all sweep lags 32 through
769 the binomial calculation bounds the relative error from the
ideal response by .00204 including a \(10^{-9}\) tolerance on the
input sign probabilities. The product error bound before attenuation
is \(|A|e_B+|B|e_A+e_Ae_B\), with \(e_A=4\cdot10^{-9}\) and
\(e_B=4\sqrt2\cdot10^{-9}\). Use .0021 for inference. The six
computed magnitudes disagree across the two patterns by at most
.001286 relatively. This finite residual is retained.

## Predictions without pair 12

Give the inverse just the four magnitudes 01, 23, 02, 13 and a
relative calibration. Hide the sweep settings and gains. In the
equal modular spacing interpretation, \(X_i=r^i\) and
\(D=r+2+1/r\), hence \(r=2/(D-2+\sqrt{D(D-4)})\).
Thus \(-\log r\) is the rate times the hypothetical common step.
Bound D by multiplying its estimate by
\((1\pm.0021)/(1\mp.0021)\). The two recovered intervals include 7.8.
For \(m=1\), \(Z=(z/(1-z))r(1+r)\). A direct cross-ratio inverse
then gives the hidden gap
\[
 n_{12}=n_{03}\left(\frac{Dz}{1+(D-1)z}-z\right).
\]

| Control | Prompt bound on \(c\) | Signed bound on \(c\) | Signed bound on \(\ell H_0\) | Predicted sweeps for 12 | Held lag |
| --- | --- | --- | --- | --- | --- |
| First | .7104–.7459 | .7159–.7404 | .1491–.1656 | 164.898–165.163 | 165 |
| Second | 1.9584–2.0210 | 1.9679–2.0113 | −.3359 to −.3261 | 230.803–231.232 | 231 |

Both the sign and magnitude for pair 12 are omitted from the fit.
The signed split supplies the span in sweeps as well as the fraction.
The prompt comparison gives the fraction without a sweep-to-time
conversion. The normalized chord residual on opening the held
magnitude is below .0011 in both cases. The two opposite initial
expansion signs refer to the conditional interval interpretation.

## A constraint on matching to G

The [P and Q clock readings](rail_clock.md) use release
`20261203-electric-seams-v1`, seed 2026120202, Level 202 at radius 3,000,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The clock receipt gives sampling failure below .000475 under its
calibration. For G visits 0, 3, 6 and 9 use the one common step
\(\Delta s\) on the fixed 1,8 corner. Direct identification gives
\(r=e^{-6\pi\Delta s}\) in [.17739446,.17830506]. The expanding
half-line predicts \(z=1/(1+r+r^2)\) between .82637 and .82723.

If each optical gap must be an exact integer number of sweeps in a
fixed unit, the three gaps must be \(m(q^2,pq,p^2)\), where \(r=p/q\)
is reduced and \(m\) a positive integer. The bracket lies between
\(3/17\) and \(5/28\). Set \(j=17p-3q,\ k=5q-28p\), both positive
integers. Then \(p=5j+3k\ge8,\ q=28j+17k\ge45\).
The smallest total is 2449 sweeps since \(8/45\) is inside the bracket.
That exceeds the 770-sweep horizon here. A tolerance of one quarter
sweep admits 506, 90 and 16 by dividing the exact triple by four and
rounding. The result tests only the proposed exact identification.
The two paths have no measured common optical trigger with G. The
prepared controls select neither the actual G branch nor the
proper time of a sweep.

## Replay from the repository root

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m "$m.rail_branch" | cmp - "$k/rail_branch.json"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q "$k/test_rail_branch.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailBranch.lean")
```
