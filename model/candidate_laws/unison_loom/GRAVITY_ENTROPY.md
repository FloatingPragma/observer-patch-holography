# Which entropy comparison would establish gravity on Loom?

**2a · Observer measurements.** The [existing receiver](RIM.md) is
stationary at one reference radius. Reusing its fixed settings for
smaller balls fails. Two functions of the **same admitted loop report**
give a bounded reader whose finite stationarity error is \(O(\ell^6)\)
for the statistical balls, with one exchange rate. No new detector,
drive, repair rule or settlement enters.

**2b · Shared events.** For **one curvature contraction** the two
remaining comparisons are an independent physical survey of the same
ball and the source journal's energy in that ball. Both must use the
same perturbation, clock and calibration. For the static source inferred
from clocks and motion, five directions suffice in general, two under
isotropy. The eight settlements do not supply those identifications.

[Replay](gravity_entropy.py) · [Measurements and calculated families](gravity_entropy.json)
· [Tests](test_gravity_entropy.py) · [Finite inequalities](GravityEntropy.lean)

## Work backwards from the reading

In [the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
let \(C_\ell=4\pi\ell^4/15\), with \(\ell\) the flat radius of the
matched volume, and fix one timelike unit normal \(n\) at one event.
For entropy change \(s_n\) in nats and angular area change \(a_n\), define

\[
 e_b\ge |s_n-2\pi C_\ell T_{nn}|,\quad
 e_a\ge |a_n+C_\ell(G_{nn}-\Lambda)|,\quad
 e_s\ge |s_n+\eta a_n|.
\]

The [scalar bound](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L135)
gives \(|G_{nn}-\Lambda-2\pi T_{nn}/\eta|\le
\epsilon=(e_b+\eta e_a+e_s)/(\eta C_\ell)\).
The same calculation applies to differences between two sourced
preparations with common vacuum term, subtracting their contractions.
Once \(e_s\) is proved, a physical survey and a source comparison
bound the other two terms. No additional measurement of a tiny pull
is required for this conclusion.

* **Survey.** Identify the preparation ball with the geodesic rest ball
  of matched events. Calibrate its spatial scale and time convention.
  One way to check volume is to integrate the transverse areas of
  nested rims against independent proper radial intervals. A single
  rim, radial delays alone or equal numbers of writes leave this open.
  Include the statistical-to-proper area discrepancy and the geometric
  remainder in \(e_a\).
* **Source.** Compare the *same* entropy change with a separately
  normalized stress or modular-energy reading. The paper's
  [first law](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
  is a tangent law on the specified field and reference. For a finite
  change its error must also cover relative entropy. A measured
  electric transfer is a current. Its identification with this
  weighted energy, the action unit and duration per report remain open.
  Defining \(T_{nn}=s_n/(2\pi C_\ell)\) would remove this test.

The [central theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
has its own shortcut. It needs the source's polarized drive and journal
action, common boosted cuts, fresh central reference and measured
opening Hessian proportional to the same null dyad, with its specified
clock and gain. A uniform change of admission in the comparison below
does not give that Hessian. The [surface balance](SURFACE.md) and
[clock tests](HAND_CLOCK.md) do not establish those premises.

## One, two, five or ten directions

Let \(X=G+\Lambda g-(2\pi/\eta)T\). These are counts of calibrated
directions at **one event**, independent of how many homes receive
the result.

| Observable and hypothesis | Sufficient comparisons and bound |
|---|---|
| One specified \(X(n,n)\) | One, error \(\epsilon\). |
| General symmetric tensor | [Ten](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175), component error \(17\epsilon/8\). Fewer leave a linear kernel in ten dimensions. |
| Static source \((X_{00}+\sum_i X_{ii})/2\) | [Rest plus four tetrahedral boosts](../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticScalarReadout.lean#L212) of Lorentz factor two, error \(2\epsilon\). [Five are minimal](../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticScalarReadout.lean#L646) among exact linear readings without symmetry. |
| Rotation-invariant residual \(X=\mathrm{diag}(d,p,p,p)\) | Rest gives \(d\). One factor-two boost gives \(b=4d+3p\). Thus \(\lvert p\rvert\le5\epsilon/3\), and the static source is \((b-3d)/2\) with sharp error \(2\epsilon\). |
| Independently proved \(X\propto g\) | One timelike reading suffices. A constant-curvature family with vacuum stress is this special case. It tests no localized attractive source. |

One speed cannot suffice under spatial isotropy alone. For
\(g_*=\gamma^2\), \(d=g_*-1,\ p=-g_*\) give a zero reading at that
speed and a nonzero static source ([proof](GravityEntropy.lean)).
The isotropy assumption concerns the residual at the matched event.
If both measured forms are invariant under spatial tetrahedral turns,
the three half-turns kill the mixed entries and cyclic permutation
equates the three pressures. The internal gauge rotations and a round
chart alone do not establish that symmetry.

## The comparison across radii

Use the gated [magnitude ruler](BLIND.md), \(B=CL^2\),
\(a^2=Bq,\ \alpha=4\pi B,\ v=\sin^2\chi\), so
\[
 A=\alpha qv,\qquad V=2\pi a^3(\chi-\sin\chi\cos\chi).
\]
The reference is \((q_0,w)\) with \(q_0=1/2\). For a change in
\(u=1-q\) at fixed \(V\),
\[
 \Phi(w)=w-\tfrac32(\chi-\sin\chi\cos\chi)\cot\chi,\qquad
 q_0 v'=w-\Phi,\qquad A'=-\alpha\Phi .
\]
This also gives the exact finite-radius weight for the **conditional
round static metric**. Integrating the paper's
[curved weight](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
\(a(\cos t-\cos\chi)/\sin\chi\) against \(4\pi a^3\sin^2t\,dt\)
over \(0\le t\le\chi\) gives \(C_{\rm dS}=4\pi a^4\Phi/3\).
Hence \(-A'/C_{\rm dS}=3/(Bq_0^2)\), the derivative of \(3/a^2\).
At the original \(w=9/16\), an independent round circumference
survey should find fractional derivative \(-\Phi/(2q_0w)=-0.1722\)
per unit \(u\). Holding the same chart radius gives −1. A gate that
only thins reports can leave an independent physical range unchanged.
This is a discriminating comparison if the events can be matched.

**Why the original fixed settings fail.** Write \(s=1/3\) for the
meter precision and \(h_j(v)=E H^j=e^{-2sj(1-v)/(1+j)}/(1+j)\)
for the [bounded response](RIM.md). With the original offset
\(c=h_1(w_*)(1-sw_*)\), \(w_*=9/16\), its blank slope tends to
\((c-h_1(0))/2\ne0\) as \(w\downarrow0\). The entropy slope tends
to about 0.00469 nats while \(\Phi=w^2/5+O(w^3)\). Shrinking the
ball with the original settings therefore loses the cancellation.

**Calibrate on the reference volume before varying the source.**
Keep \(k=h_1(w_*)/2\), so \(\eta=ks\ln4/\alpha\) is common.
For recorded exterior bit \(F\), response \(H\) and the [same independent
uniform](aperture.py), route the blank below the threshold
\[
 \tfrac12+k\{F[G(H)-c_w]-q_0sw\}.
\]
Each row below specifies a separate reading of those records.

| Reader | \(G(H)\) | \(c_w\) |
|---|---|---|
| One moment | \(H/h_1(w)\) | \(1-sw\) |
| Two moments | \(4H/h_1(w)-9H^2/(4h_2(w))\) | \(7/4-sw\) |

Both are valid probabilities on the entire unit square. For the first
reader the gain in [Rim.lean](Rim.lean) is \(k/h_1(w)\le8/13\)
by \(e^{-3/16}\ge13/16\). The offset in raw H units is at least
\(2/9\), and the sum of offset and reference subtraction is at most
\(1/2\). For the second, the ratio of linear to quadratic coefficients
in magnitude is \((32/27)e^{-s(1-w)/3}\ge256/243\). Thus
\(0\le G(H)\le(64/27)e^{2s(1-w)/3}\le64/21\) by completing the
square. The lower and upper threshold changes are bounded by
\(-7k/4\) and \(k(64/21-17/12)\), with \(k<1/4\).

Put \(z=s(v-w)\). With the Rim independence assumptions the blank
probability satisfies
\[
 p-\tfrac12=k[s(qv-q_0w)+qR(z)],\quad
 R_1=e^z-1-z,\quad R_2=4(e^z-1)-\tfrac94(e^{4z/3}-1)-z .
\]
Both remainders and their first derivatives vanish at zero, so
\(S'=-\eta A'\) at **every** reference. The one-moment rule equals
the original at \(w_*\) and retains the global ceiling at each
reference by convexity. The second rule has a signed remainder.
For finite changes use its error bound instead of a global maximum.

## Finite changes and the small-ball test

Write \(\Delta S=S(p)-S(1/2)\), \(\Delta A=\alpha(qv-q_0w)\).
The [finite identity and inequality](GravityEntropy.lean) give
\[
 \Delta S+\eta\Delta A=-D(p\Vert1/2)-kqR(z)\ln4,\qquad
 0\le D(p\Vert1/2)\le4(p-1/2)^2 .
\]
Here D is binary relative entropy. For reader two,
\(R_2''(z)=4(e^z-e^{4z/3})\), so on \(|z|\le1/3\)
\(|R_2''(z)|\le(4/3)e^{4/9}|z|\). Integrating twice gives
\(|R_2|\le(2/5)|z|^3\). Thus an explicit finite allowance is
\[
 e_s=4(p-1/2)^2+\tfrac25 kq\ln4\,|z|^3.
\]

Indeed \(V=(4\pi/3)(Bqv)^{3/2}(1+3v/10+O(v^2))\).
At fixed positive \(q\) and matched volume this gives
\(Bqv=\ell^2-\ell^4/(5Bq)+O(\ell^6)\).
Consequently \(-\Delta A/C_\ell\to3/(Bq)-3/(Bq_0)\),
\(z=O(\ell^2)\) and \(p-1/2=O(\ell^4)\).
Reader two gives \(e_s=O(\ell^6)\), sufficient for the entropy
part of the tower. The estimate is uniform for q bounded away from zero.
The resulting held prediction for an independent homogeneous rest
energy reader is
\(\Delta T_{nn}=(\eta/2\pi)[3/(Bq)-3/(Bq_0)]\)
to leading order, if this is the physical ruler and its exchange rate.
The corresponding target at \(q=1/3,\ B=1\) is about 0.00379 in
the adopted units. This value has not been used to calibrate any
source instrument.

The simpler reader has a useful exact obstruction. Its normalized
residual tends to
\(-15s(q-q_0)^2/(2Bq q_0^2)\), because \(R_1=z^2/2+O(z^3)\).
For **paired** preparations \(q_-q_+=q_0^2\) these leading defects
cancel by [reciprocity](GravityEntropy.lean). This already suffices
for their difference. It does not remove either individual defect.

The [calculation](gravity_entropy.json) uses \(B=1,\ q_-=1/3,\ q_+=3/4\).
Individual columns are for \(q_-\), with signed entropy residuals
divided by \(\eta C_\ell\). The last column subtracts the two
one-moment residuals. These are predictions of the matched family.

| Reference w | \(-\Delta A/C_\ell\) | One | Two | Bound for two | Paired one |
|---|---:|---:|---:|---:|---:|
| 9/16 | 3.53738 | −0.34602 | 0.00119 | 0.03676 | 0.13751 |
| 1/16 | 3.04155 | −0.78358 | 0.00350 | 0.00651 | 0.01294 |
| 1/256 | 3.00252 | −0.83026 | 0.00024 | 0.00044 | 0.00079 |
| Limit | 3 | −5/6 | 0 | 0 | 0 |

## What the settled reports check

The [reader](gravity_entropy.py) reuses the [matched apertures](aperture.py)
on the eight [deliveries](manifest.json), receivers 0 and 79 or 319,
through active write 24 or the earlier stop. At L2 the 986 admitted
reports have \(\sum H^2=262.14\) against \(263.68\pm8.94\), using
\(h_4-h_2^2\) for variance. At \(w=9/16\) the first reader reproduces
1,035 blanks on 2,057 offers. Reader two gives 1,031 against
\(1,021.22\pm22.65\). The latter gains 1.79 nats over freezing v
at w. It loses 0.18 nats on L1. Predictions condition on actual
splits and settings. The separate meter errors and auxiliary uniforms
are independent under this conditioning. Reusing reports across readers
and radii gives dependent results.

At \(w=1/256\) only **one** admitted L2 setting lies inside the
reference ball and none at opening. These checks do not estimate the
shrinking-volume slope. The family calculation uses the calibrated
response law. In particular the observer can change k in software
without changing the raw data. No physical value of \(G_N=1/(4\eta)\)
is determined this way.

~~~sh
python3 -B -m model.candidate_laws.unison_loom.gravity_entropy
python3 -B -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_gravity_entropy.py
cd Lean && lake env lean ../model/candidate_laws/unison_loom/GravityEntropy.lean
~~~
