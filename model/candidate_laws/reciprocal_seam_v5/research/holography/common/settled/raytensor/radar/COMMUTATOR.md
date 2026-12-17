# A two-launch curvature test with unknown clock rate

**2b · Result.** Two free launches along each bearing make a local tidal measurement possible even when the reader displays a smooth nonlinear function of proper time. A ratio of three such readings needs no external time unit. For a sharp source the calibrated conformal response and a pure change of coordinates make different predictions for this ratio, although their angular and fixed-setting timer strains coincide.

**2a · What is measured.** The [coincidence follow-up](../coincidence/README.md) supplies a forecast of the first-order half difference, **.000842084 ± .000000090** from the central clock and **.000842092 ± .000000078** from three held angular settings. These are conditional predictions for an additional pulse comparison. This calculation uses the equilibrium reference in the [mark counts](../coincidence/marks.json). The centre-referenced geometry experiment is separate. The counts contain no matched flight histories. [Assigning them directly to stationary light cones](CONE.md) fails a separate sign test.

[Plan](PLAN.md) · [Reader and algebra](commutator.py) · [Independent metric simulation](relaunch.py) · [Receipt](commutator.json) · [Tests](test_commutator.py)

## Two origins on one running clock

Use the [one-clock experiment](README.md#a-single-directional-comparison) on a freely falling central path. At displayed dates $0,bx$ let two distinct free reflectors meet the observer, departing in the same parallel-transported unit bearing $e$. Each sends back the tagged pulses immediately. Require a smooth common metric and sufficiently local, unique null legs. The labels a and b below denote echo maps for the two reflectors. They have no relation to home names. A capital denotes using a stored pair backwards. Read words **from left to right**.

Start at displayed date $tx$. In each bearing compare the final dates of
$$
 U=\mathrm{ABab},\qquad W=\mathrm{B}\,U\,\mathrm{b},\qquad
 \Delta_e(x)=\operatorname{end}(UW)-\operatorname{end}(WU).
$$
Keep the launch order, subtraction and orientations fixed. The [order-only test](README.md#a-finite-order-only-rejection-of-flat-free-flight) uses upper and lower chains of registered pairs if exact matches are unavailable. Flat inertial motion gives commuting translations for $U,W$ in proper time, even if each reflector adds a constant proper wait. Any common strictly increasing display preserves that equality. General waits, acceleration or using different time displays between the two launches can violate it.

Let the two local echo slopes at launch tend to $m,n>1$, respectively. Each slope is invariant under smooth common clock relabelling. It can be read at its own origin and equals $(1+v)/(1-v)$, where $v$ is that mirror's launch speed. Choose $b>0$, $t>b[1+n(m-1)]$ so all inverse steps lie strictly after the relevant launches at small $x$. With $d\tau/d(\mathrm{display})=\lambda>0$ at the first launch,
$$
 \boxed{\lim_{x\downarrow0}\frac{\Delta_e(x)}{C x^3}=
 -\lambda^2 R(n_0,e,n_0,e)},\qquad
 C=\frac{b^2(m-1)^2(n-1)^3(n+1)}{4mn^2}
 \left[2t+b\big((m-1)n(n-1)-m-1\big)\right].
$$
Here $n_0$ is the observer's unit tangent. The bracket is positive since $t>mb$. A scale drift common to the mini-survey is allowed. Independent clocks in distinct directions need a relative calibration. If each frame uses one clock, [reciprocal planes](ISOTROPY.md) can supply that calibration across frames. For general data divide by the corresponding $C$ before comparing directions.

**Derivation.** In central proper time the [free-flight expansion](README.md#clock-calibration-from-new-releases) about launch $a$ is
$$
 f_{a,M}(u)=a+M(u-a)+\kappa M(M^2-1)(u-a)^3/12+O((u-a)^4),
 \quad \kappa=-R(n_0,e,n_0,e).
$$
Its inverse replaces $M$ by $1/M$. At the second launch the curvature differs by $O(x)$, which does not affect the cubic limit. In proper time first use origins $0,bx$, start $tx$ and write the running date as $xj+\kappa x^3 k+O(x^4)$. For each letter with dimensionless origin $o$ and appropriate slope $M$ update simultaneously
$$
 (j,k)\longmapsto
 (o+M(j-o),\;Mk+M(M^2-1)(j-o)^3/12).
$$
From $(t,0)$ both words end with $j=t+b(m-1)(n-1)(1+n)$. Subtracting their second entries gives $C$. The [symbolic test](test_commutator.py) checks the identity for arbitrary slopes, origins and starting fraction. For a smooth display, convert the launch separation and starting offset to proper time. Both acquire the same leading factor $\lambda$. Their higher terms cancel from the affine part since its commutator is identically zero for every separation and start. The cubic difference acquires $\lambda^3$ and converting the end dates back removes one factor.

Take $b=1/10,t=3/5,m=3/2,n=5/2$ (speeds $1/5,3/7$). Then $C=5733/6400000$. For different bearings at the two launches the same calculation gives $(2184273\kappa_a-1954953\kappa_b)/256000000$ in place of $C\kappa$ in proper units. Misalignments do not average away. To estimate the limit, chain widths and timestamp errors must be $o(x^3)$, with a separate truncation bound or a convergent shrinking sequence. The finite order test needs only separated brackets. At $x=.1$ in unit de Sitter the difference is about $8.97\cdot10^{-7}$ in proper units. The signed directional contrast below is smaller still. No such clock resolution is established for the fork.

## Which geometric response the three bearings distinguish

Use a rest frame X,Y,Z with a sharp ray $u=(3/5,4/5,0)$. Write $D_i$ for the boxed limit and form in each sign bank
$$
 {\cal T}=\frac{D_X+D_Y-2D_Z}{D_Z},\qquad D_Z\ne0 .
$$
The clock scale may even differ between banks. In the [family of completions](../COMPLETION.md), let $\alpha=1/(3\pi)$ now multiply the measured angular strain and reserve $\zeta$ for the physical response. In the notation there the half metric variation, up to the common centring gauge, is
$$
 k=-\alpha sB^2 g/7+(\alpha-\zeta)\,ds\odot d(B^2)/7 .
$$
All $\zeta$ give the same strain on tangents with $ds=0$. Removing a Lie derivative gives $-\zeta s B^2g/7$. At O, $B=0,s=1$, so the conformal exponent has vanishing value and gradient and Hessian $-2\zeta p\otimes p/7$ for $p=(1,u,0)$ restricted to the tangent space. Its spatial minus timelike diagonal Hessian gives the variation of $R(n_0,e_i,n_0,e_i)$. Equivalently use the directional tip of [the cone calculation](../cone/CONSTRAINT.md). In unit-radius time,
$$
 D_i/\lambda^2=1-\epsilon(2\zeta/7)(1-u_i^2)+O(\epsilon^2),
 \qquad {\cal T}'(0)=2\zeta/7 .
$$
In particular the angular normalization alone leaves a **zero** prediction possible at $\zeta=0$. The full conformal assignment $\zeta=\alpha$ gives $2/(21\pi)$. Additional Weyl curvature could also change this contrast. This tests the stated continuation. For unrestricted curvature use the [twenty-direction comparison](README.md#from-directions-to-an-open-spacetime).

## Two independent count channels for the forecast

Use [v5 World fork 204](../SCREEN.md#2a--one-event-for-every-shared-reading), Level 202 job 20261216-v5-r13952-02, shot 0, [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The archive supplies the opening. The [follow-up](../coincidence/reader.py) simulates H's active versus blank decisions and separate A,C renewal banks. Use the native-gain rest settings, recording all opportunities. The [reader](commutator.py) verifies the manifest, [reference](../coincidence/reference.json) and marks and calls [the original aperture estimator](../coincidence/forecast.py) on the centre and three axial positions. Its $2^{60}$ grouped trials per sign per setting are simulations. Reconstruction uses neither elapsed processor time nor a supplied return stamp.

For the prescribed shutter let $y=R e_i$, $s=\sqrt{1-R^2}$ and $F_i=1/6-R^2u_i^2$. With $p=1/2+\epsilon q_i$, $q_i=F_i/28$, the agreement probability conditional on equal answers is $p^2/(p^2+(1-p)^2)$. The [coincidence multiplier](../coincidence/Agreement.lean) is the common reference rate $b_*=4\alpha/\sqrt2$ times $s/\sqrt2$. Thus the resulting opening probability is
$$
 Q_i=\tfrac12+\frac{\epsilon h_i}{1+4\epsilon^2q_i^2},
 \qquad h_i=\alpha s F_i/7,\qquad h_0=\alpha/42
$$
at the ideal reference. Here $h_0$ denotes the centre. One route counts angular openings. A separate renewal gate applied to a polar pair gives probability $Q_i s^2/2$ of disagreement per opportunity. The probability of terminating by disagreement is its square root. Inverting the observed hit fraction $p_{\rm hit}$ gives $2p_{\rm hit}^2/s^2$ for $Q_i$ under that clock rule.

On the full conformal assignment, $R=4/5,s=3/5$, the independent predictions for the linear term in $[{\cal T}(+\epsilon)-{\cal T}(-\epsilon)]/2$ are
$$
 12\epsilon h_0 =
 \frac{2\epsilon}{sR^2}(2h_Z-h_X-h_Y) =
 \frac{2\epsilon}{21\pi}.
$$
The identity uses $u_Z=0$ and $u_X^2+u_Y^2=1$. No other angular points enter. These predictions were formulated after inspecting the counts. Only the future radar comparison is a new held measurement.

| Estimator, $\epsilon=1/36$ | Centre | Three transverse settings |
|---|---:|---:|
| Opening | .000842091 ± .000000045 | .000842092 ± .000000078 |
| Shared pair renewal | .000842084 ± .000000090 | .000842104 ± .000000259 |
| Single decision | .000421046 ± .000000045 | .000421036 ± .000000078 |
| Independent gates on the pair | .001684182 ± .000000127 | .001684175 ± .000000366 |

The two controls break the common gain, one halving it and the other doubling it. The [receipt](commutator.json) keeps the input secants. The displayed errors propagate the count bounds alone, using the original exponent 32 and rounding allowance for each input. A union bound over 32 frequencies costs at most $64e^{-32}$ under the simulated sampling laws. The calibrated reference interval differs from $b_*$ by less than 7 parts per million. The finite confirmation correction is at most 4 parts per million since $|q|\le1/28$. Allow 12 parts per million on each nominal input before subtraction, or below $2\cdot10^{-8}$ additional absolute forecast error for the first two rows. These do not cover the physical assignment or unknown higher-drive metric terms.

## Independent two-launch integration

[The metric control](relaunch.py) uses one conformally flat metric per sign with
$$
 g_\pm=P_\pm^{-2}\eta,\quad
 P_\pm=1+\eta(X,X)/4\ \pm (pX)^2/(756\pi).
$$
Here $p=(1,u)$ in four coordinates. The pole Hessian gives $D_i=1\mp d(1-u_i^2)$ on proper time with $d=1/(378\pi)$. Thus the exact limiting half difference in this control is $d/(1-d^2)$. The code integrates the central geodesic, parallel transports its three axes, releases each second mirror at its own later event, and solves both legs of every pulse by null intersections. Neither the counts nor the cubic return series supplies the legs.

| Launch scale $x$ | Half difference |
|---:|---:|
| .1 | .000844429 |
| .05 | .000842675 |
| .025 | .000842235 |
| Analytic limit | .000842090 |

**Finite resolution.** In an exactly isotropic comparison with the same launch display, speeds, query and clock in each bearing, the full return maps agree across directions at every scale. Hence the finite numerator vanishes without extrapolation. Use the two registered endpoint brackets per axis from the [ordinal test](README.md#a-finite-order-only-rejection-of-flat-free-flight). If each of the six ends is known within $\delta$ in display units, the undivided numerator $\Delta_X+\Delta_Y-2\Delta_Z$ is known within $8\delta$. At $x=.1$ it exceeds $7\cdot10^{-10}$ in magnitude on both signs of this control. Endpoint bounds of $8\cdot10^{-11}$ about these nominal values would separate them from exact isotropy. This is a target for the **final brackets** after propagation of all comparison errors. Unequal slopes, starting stamps or mirror delays can break the exact finite null. The test addresses exact isotropy. A particular first-order continuation still requires control of higher orders.

These are floating checks of the geometric reader. The metric realizes the required pole curvature. Its off-pole field evolution and its identification with real v5 events are separate questions. The [common-clock service](../../skyflight/SHARED.md) supplies stationary hit gaps. The [subdivision protocol](../../skyflight/SUBDIVIDE.md) can recover statistical rapidity. Neither protocol identifies the two prompt free trajectories used here. At fixed service settings stationary mean delays are translations, whose commutator vanishes. The aggregated coincidence marks omit even the ordering of the pulse pairs required for an ordinal test.

Replay from the repository root.

    r=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.radar
    .venv/bin/python -B -m "$r.commutator"
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$r.test_commutator"
