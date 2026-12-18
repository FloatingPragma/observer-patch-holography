# What would establish a physical pull?

**2b · Shared measurements.** A definite target for Loom is an
observer's prediction of **extra inward acceleration** of an
independently released probe, compared with a reference preparation
at the same area radius. The unperturbed patch can be expanding.
We specify a static spherical comparison within its horizon.
Attraction here means the change in acceleration. The total motion
can still be outward.

The smallest test we found for this target uses **one combined
source measurement and one radial comparison**. They can be obtained
from two enclosing rims and local balances. It does not require
reconstructing all ten tensor components. The finite implication
is established. Its physical inputs on Loom remain open.

[Lean reduction](LocalPull.lean) · [Analytical controls](test_local_pull.py)
· [Source and two rims](GRAVITY_DEPTH.md) · [Entropy and area](GRAVITY_ENTROPY.md)
· [Direct measurements](GRAVITY_DIRECT.md) · [What the carrier provides](CARRIER.md)

## Domain and units

Use a small change between two matched static, spherical preparations
with a common positive background scale a. Work to first order.
Assume the records admit an area coordinate R, \(c=1\), and a
static metric in the tested region,
\[
 ds^2=-W(R)\,dt^2+dR^2/F(R)+R^2d\Omega^2,\qquad W,F>0.
\]
Clocks, area, volume, the source and the release comparison must refer
to the same events. A radial release follows the geodesic law in this
description. Fix \(\Lambda=3/a^2\) between preparations and write
\(\delta\) for the first change. The source and supports are inside
both rims. Assume the spatial response in **thm:source-ball** of the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
with the radial mass derivative confined inside the rims. This is a
physical hypothesis. No assumption that \(W\) is proportional to F
or that clocks already show a pull is used.

## First comparison · What source do the rims weigh?

Use dimensionless rim radii \(r_1<r_2<1\), with \(n_i=\sqrt{1-r_i^2}\).
Let \(E=\int N\,\delta\rho\,dV\) be the independently calibrated
redshift-weighted energy of the source, \(B=\int\delta\rho\,dV\),
where \(N(r)=\sqrt{1-r^2}\). Let \(\eta>0\) be the same physical
entropy per area for both comparisons. The paper's modular law and
its fixed-volume area formula respectively give
\[
 b_i=\frac{r_i\,\delta S_i}{2\pi a}=E-n_i B,\qquad
 c_i=\frac{-\eta r_i\,\delta A_i|_V}{2\pi a}
      =4\eta(\mu-n_i J).
\]
Here \(\mu=a\,m_{\rm ext}\) and
\(J=a\int m'(r)/N(r)\,dr\) use the source paper's dimensionless
mass variation m. The second equality in each expression requires
a separate calibration or proof. If approximate, include errors
from those equalities as well as stationarity. Only the signed
combination below is needed,
\[
 d_i=(E-n_iB)-4\eta(\mu-n_iJ),\qquad
 D=\frac{n_1 d_2-n_2 d_1}{n_1-n_2}=E-4\eta\mu .
\]
Thus \(d_i\) is bounded by combining first-law, area and entropy
errors on the same comparison. A sufficient bound given
\(|d_i|\le e_i\) is \(D\le(n_1e_2+n_2e_1)/(n_1-n_2)\).
Closely spaced rims amplify errors.

The [two-rim identity](LocalPull.lean) removes both unknown profile
moments. One rim cannot separate them in this class. Changing
\((E,B)\) by \((n_i z,z)\) keeps that reading unchanged. A known
profile, another bound or a directly measured weighted contrast
could replace one of the rims. Reserve a third radius for a check
of the linear dependence on n. At this stage the spatial change
at the release radius is \(f=\delta F=-2\mu/R\).

## Second comparison · Do the clocks respond?

At just the release event put
\[
 u=R^2\delta(G_{\hat0\hat0}-\Lambda),\qquad
 P=R^2\delta(G_{\hat r\hat r}+\Lambda).
\]
For a radial observer with nonzero rapidity b, let
\(t=\sinh^2 b>0\). Its scaled contraction v satisfies
\(v=(1+t)u+tP\) by staticity. These symbols denote curvature
contractions that can be bounded by the [finite entropy and area
comparisons](GRAVITY_ENTROPY.md). In the stress-free exterior the
bounds reduce to residuals. A nonzero known stress variation must
be included. The rest term is already zero if the full spatial
hypothesis holds in an exterior neighbourhood, since
\(R^2\delta(G_{\hat0\hat0}-\Lambda)=-(Rf)'\).
Then **one** nonzero radial boost suffices at the tested radius.
If only the value of f at that radius is known, use rest and boost.
No assumption of equal radial and tangential stresses is needed.

The radial geodesic equation at release gives inward acceleration
\(F W'/(2W)\). Write g for its change, per unit proper time squared
in the measured area coordinate. The static radial identity
\(R^2G_{\hat r\hat r}=F-1+R F W'/W\) gives \(P=f+2Rg\).
The vacuum term cancels on taking the same-background difference.
Combining these identities gives the [checked result](LocalPull.lean)
\[
 4\eta R^2 t\,g=t(E-D)+2\eta R\,[v-(1+t)u].
\]
In particular, for this domain the exact criterion is
\[
 \boxed{\quad g>0\quad\Longleftrightarrow\quad
 tE>tD+2\eta R[(1+t)u-v].\quad}
\]
It suffices to establish a lower bound on E and upper bounds on
the two deficits. For \(D\le d,\ (1+t)u-v\le e\),
\[
 g\ge\frac{t(E-d)-2\eta R e}{4\eta R^2t}.
\]
When both deficits vanish the extra attraction is
\(E/(4\eta R^2)\). The proof requires no separate resolution of
g if the lower bound is positive. This is a local release test.
A full exterior metric and a deflection along a ray require the
corresponding comparisons throughout the region.

**Why the second comparison matters.** Keep exactly the same F and
choose the lapse gradient \(W'/W\) to keep \(F W'/W\) unchanged.
Locally a positive W with this derivative always exists. It gives
the same rest and area readings and zero extra acceleration.
Choosing \(W\propto F\) instead gives \(\mu/R^2\). The
[controls](test_local_pull.py) check both readings on the same spatial
response, with and without a cosmological term. The Lean file checks
the finite algebra from the named hypotheses. It does not prove the
geometric identities or meter calibrations from the repair dynamics.

## What Loom actually supplies

**1 · Repair and 2a · measurements.** These tests use the same
[eight settlements](manifest.json), receivers 0 and 79 or 319 and
active origin clocks. None identifies a released body by assumption.

| Route | What the records or proof establish | What still matters for the inequality |
|---|---|---|
| [Field and entropy](GRAVITY_DEPTH.md) | On 2,304 withheld L2 reports the actual current wins by 513.66 nats over recomputing the nonlinear dynamics without it. This changes a conditional Gaussian mean at fixed covariance, hence gives zero entropy change in that menu. | An independently calibrated regional energy or modular comparison tracking the same source. Changing a threshold can reverse a reported entropy slope. |
| [Small regions](GRAVITY_ENTROPY.md) | Two functions of the same loop reports give a statistical receiver with one exchange rate and stationarity error of order \(\ell^6\). Only one admitted L2 observation lies inside the smallest test ball. | Calibrate the statistical regions as common physical balls at matched volume and establish the same area coefficient and source ledger for both frames. |
| [Clock and direct motion](GRAVITY_DIRECT.md) | Of 4,326 L2 solitary contacts with unequal prior tick counts, 49.26% ended at the slower endpoint. The comparator makes this probability exactly one half. The assigned height clock by itself gives zero localized mass in the exterior test. | Identify an independent clock, common range, compact source and released probe, or obtain the radial comparison from their local balances. A solitary discrepancy has no proved free-fall law. |

The [slow band](CARRIER.md) supplies directions for a comparison
of responses. It gives no proper volume and no source calibration.
These results leave both zero and nonzero extra attraction possible
for other effective readings. The conditional inequality narrows
the measurement problem. Physical gravity remains open.

~~~sh
python -B -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_local_pull.py
cd Lean && lake env lean ../model/candidate_laws/unison_loom/LocalPull.lean
~~~
