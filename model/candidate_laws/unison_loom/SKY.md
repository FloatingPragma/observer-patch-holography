# What the observer can recover inside the sky

**2a · Field measurements.** Home 0 can form an explicit scalar
wave throughout a three-dimensional ball from the history of two
angular bands. Another set of reports predicts those values within
the tested errors. The formula admits both an expanding de Sitter
reading and a flat one. The test detects the loop force. It cannot
choose the metric.

**2b · Observer and clock.** The [count construction](INSIDE_OUT.md)
works without a prior field. It predicts which versions an observer
can compare. It supplies neither the duration of a light trip nor
the growth of a fixed separation. The [hand clock](MODULAR_CLOCK.md)
has a measurable phase. Identifying its modular parameter with
that of the optical current is a further hypothesis.

[Plan](SKY_PLAN.md) · [Reader](sky.py) · [Cut data and scores](sky.json)
· [Tests](test_sky.py) · [Lean identities](SkyReadings.lean)
· [Direct current check](SKY_CURRENT.md) · [After removing the drive](WINDOWS.md) · [Expansion test](EXPANSION.md)

## Step through an observer's history

From the repository root run the following and open the generated
file in a browser. It contains all eight deliveries in projected
form and needs no connection.

~~~sh
python -B -m model.candidate_laws.unison_loom.sky_view loom-observer.html
~~~

![Two readings and their difference for receiver 0 on L2-7093](loom_reader.png)

[Viewer builder](sky_view.py) · [Display](sky_template.html)
· [Settled records](manifest.json)

**1 · Preparation.** No new simulations, pulses or hidden state.
The input consists of the delivered measurements of a randomly
initialized sphere with 80 or 320 homes after settlement. The
reader checks both receivers and their active commitments.
For instance, on L2-7093, origin write 12 is in the ancestry
of receiver 0 from every origin by local version 35. For receiver
319 the corresponding version is 33. These counts add 23 or
21 contacts to 12. They would suffice to read that prefix **if**
each active reference exposed the underlying reports. The active
hashes alone cannot do this.

The [actual packet exchange](../../archived_laws/unison/observer.py) relays complete
journals after active write 87. The last packets arrived at local
versions 110 and 108. Receivers sealed their records at 111 and
109. The viewer uses these deliveries for a retrospective reading.
The earlier count is an extrapolation of the [ancestry rule](JOURNAL_RANGE.md)
if the sum exceeds the active stop. The time argument of the wave
uses the compared origin indices. A new delivery is no extra step
of field evolution.

In each chart the observer looks in every direction from its
own origin. The two receivers can reproduce the same map
in a common angular convention. A measured translation of
two physical viewpoints, with different rays to the same
object, is still missing. On a light cone, farther places are
seen at earlier emission times. The displayed shells are
not one simultaneous volume.

## Step 1 · Two estimates of the same surface reading

Use the [oriented stream](SURFACE.md) and retain degrees 1 and 2.
Let \(p_i\) be the mean electric coefficient at closing i and
\(x_i\) the corresponding coordinate **before** that write,
with \(p_0=0\) and \(x_1\) the measured opening contrast in
this mode. Compute two noisy estimates of the sequence p.

* Use the observed closing coefficients c directly.
* Withhold c. Use the recorded signed transfers J and the
  observed magnetic combination G. With L the cumulative sum,
  take \(\hat p=L(J-hkG)\).

Use \(x_i=x_1+h\sum_{j<i}p_j\) on each path. Here h is 1/3
and k is the modal mesh value. The second calculation uses
no hand signs or nonlinear link evolution. The two paths
share the initial contrast and the angular and instrument
conventions. The independent errors concern the closing and
loop channels conditional on the settings.

## Step 2 · A continuous sky history

Use the [exact sampled rotation](RELATIVITY.md). Between the
initial impulse of one write and its closing, let \(0<r<1\)
be the fractional step and \(\theta=2\arcsin(hk/2)\).
The post-impulse momentum is \(p_i+hk^2 x_i\). The continuous
electric reading is therefore
\[
 f_i(r)=\frac{\sin((1-r)\theta)(p_i+hk^2 x_i)+
                  \sin(r\theta)p_i}{\sin\theta}.
\]
The endpoint convention at jumps has no effect on the integrals.
At \(s=i-1+r\), expand the eight coefficients in the mean-square
one harmonics to get \(f(\hat n,s)\). This is a choice between
samples. It preserves the exact free rotation with prescribed
impulses. Only the endpoint measurements were taken.

## Step 3 · An inside reading with a specified clock

Use the null cuts of the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
**eq:cut-covariance** and **prop:inside-sky**. For now choose
\(\gamma>0\) and write \(d(s)=e^{-\gamma s}\). Take
\(J_{\rm sky}(\hat n,d(s))=f(\hat n,s)/d(s)\). Define
\[
 U(m,y)=\int J_{\rm sky}(\hat n,m+\hat n\cdot y)
                  \frac{d\Omega}{4\pi},\qquad \Phi=mU,\qquad |y|<m.
\]
The history must contain both endpoints \(m\pm|y|\). The
closer endpoint in time must already have arrived. All data
inside this window are sufficient.

Each plane profile satisfies \(U_{mm}-\nabla_y^2U=0\), since
\(\hat n\) is unit. Integrate on directions, in distributions
at a kick. Thus
\[
 \Phi_{mm}-2\Phi_m/m-\nabla_y^2\Phi+2\Phi/m^2=0.
\]
This is the conformally coupled scalar equation for the
**proposed** metric
\[
 ds_{\rm geom}^2=R^2m^{-2}(-dm^2+|dy|^2)
 =R^2(-d\tau^2+e^{2\tau}|dy|^2),\quad \tau=-\log m .
\]
[Lean](SkyReadings.lean) checks the pointwise algebra.
This construction acts on the receiver's observed histories.
The equation follows for **any** regular enough such profiles.
It supplies no reason for a detector at a proposed depth to
obey that equation. In particular it establishes no local
3+1D quantum commutator, no stress tensor or backreaction.

There are three continuous coordinates y inside the ball.
Directions are identified up to a shared rotation. With
\(v=y/m\), the observer sits at \(v=0\), and \(R|v|\) is the
assigned areal radius. At a fixed comoving separation the
assigned length scales as \(e^\tau\). A growing accessible
region and expansion of fixed separations have different tests.
Here **the latter is supplied**. The projection omits degree
zero. In particular \(\Phi(m,0)=0\) for every history.
The dipole can supply a gradient at the centre, but this scalar
cannot be the nonzero quiet central current required in the
paper. See the [separate current test](SKY_CURRENT.md).

## Step 4 · What one delay window means

Take n writes ending with write t. Put \(m=(d(t-n)+d(t))/2\)
and \(|y|=(d(t-n)-d(t))/2\). Then \(\rho=|y|/m=\tanh(n\gamma/2)\).
For each spherical harmonic, angular integration gives the
coefficient
\[
 \frac{\gamma}{2\rho}\int_0^n
 P_\ell\!\left(1-2\frac{1-e^{-\gamma u}}{1-e^{-\gamma n}}\right)
 f_{\ell j}(t-n+u)\,du .
\]
Here \(P_\ell\) is the Legendre polynomial. This follows by
averaging a harmonic at fixed cosine to the cut axis, then
changing from that cosine to delay. The code integrates each
write separately. A direct angular integral tests the formula.

Use the L1 phase estimate 0.525344 radians per active write.
With the supplied hand reference odds three and no winding,
a step is \(\Delta u=0.478189\) in modular units. **Equating**
this unit to the half-line current's parameter gives
\(\gamma=2\pi\Delta u=3.004549\). One step then assigns a
factor of 20.18 to comoving separation. The shortest integer
window is already near the assigned horizon. The centre and
intermediate shells are largely interpolation at this calibration.

| Span | Matched modular units, ρ | Slower convention, ρ | Flat radius in light travel steps |
|---|---:|---:|---:|
| 1 | 0.905558 | 0.041781 | 0.5 |
| 2 | 0.995099 | 0.083417 | 1 |
| 4 | 0.999988 | 0.165681 | 2 |

The slower control uses one e-fold per complete hand turn,
\(\gamma=0.525344/(2\pi)\). The flat control takes equal
optical steps, unit gain and the kernel
\(P_\ell(1-2u/n)/n\). No fit to physical cosmology enters.

## Step 5 · Did the withheld measurements agree?

For each band write the map above as \(Rp+\mathrm{bias}\).
Only the initial contrast contributes to the bias. For a force
multiplier a the discrepancy covariance is
\[
 RV R^T,\qquad
 V=[I+\alpha(ahk)^2LL^T]/s_{\rm meter},\quad s_{\rm meter}=1/3 ,
\]
with α from the [detector projection](SURFACE.md). This includes
all shared earlier loop errors and overlaps between cuts. Project
the whitened input residual onto the row space of \(R V^{1/2}\),
using a Cholesky factor and a relative singular cutoff of
\(10^{-11}\). Compare its squared norm with a chi-square at
the retained rank. These are comparisons between two noisy
measurements, without a prior for the unknown signal. They are
retrospective and do not imply accurate point forecasts.

| L2 comparison | Retained | χ² | Upper tail |
|---|---:|---:|---:|
| Matched units, one write | 2,896 | 2,894.72 | 0.503 |
| Matched units, two writes | 2,864 | 2,861.20 | 0.511 |
| Matched units, four writes | 2,800 | 2,786.65 | 0.567 |
| Four writes, omit current | 2,800 | 2,943.26 | 0.029 |
| Four writes, omit loop force | 2,800 | 6,117.63 | below 10⁻²⁴⁷ |
| Four writes, reverse loop force | 2,800 | 3,591.58 | below 10⁻²¹ |
| Slower convention, four writes | 2,800 | 2,767.05 | 0.668 |
| Flat, four writes | 2,800 | 2,792.75 | 0.535 |

The four-write matched comparison gives 332.20 on 368 for L1
and 1,581.10 on 1,504 for L2 without 6093, upper tails 0.910
and 0.082. The panels use the same data. These tail probabilities
cannot rank different choices of coordinates.

**Why one good fit cannot select the metric.** With matched
units and one write R has full rank. Every discrepancy is
exactly the same test as [electric balance on the original
bands](SURFACE.md) after a change of variables. Longer windows
discard combinations. The second instrument can falsify the
force model. Neither instrument reads a new radial location.
In particular one can multiply the scalar by m and divide
the detector gain by m without changing its output. The
[expansion test](EXPANSION.md) explains how a choice of
optical labels can also absorb a clock change. A different
statistical fit would require predictions of the same raw
outcomes with independent calibrations.

## Step 6 · A physical discriminator for gravity

Even after fixing the expansion convention, there is another
ambiguity. Consider a static radial optical chart
\(A(x)^2(-dt^2+dx^2)+r(x)^2d\Omega^2\) with \(A(0)=1\).
Multiply the metric by \(h(x)^2\), with h positive, smooth,
one near the centre and the observed outer stations. This keeps
the null curves and the clocks at those stations. In four
dimensions the source-free conformally coupled field transforms
as \(\phi\mapsto\phi/h\). For example, putting \(b=\log h\)
in the scalar wave operator gives
\[
 (\widetilde\Box-\widetilde{\mathcal R}/6)(e^{-b}\phi)
 =e^{-3b}(\Box-\mathcal R/6)\phi
\]
by expanding derivatives, using
\(\widetilde{\mathcal R}=e^{-2b}(\mathcal R-6\Box b-6|\nabla b|^2)\).
Thus even the boundary field and its normal derivative agree
where h is identically one.

At a radial release from rest, the centre's optical-coordinate
acceleration is \(-A'/A\) by the radial geodesic equation.
It changes by \(-h'/h\). One can choose h equal to one at the
release and still prescribe that derivative, using a localized
smooth bump times the offset from the release. This distinguishes
a physical pull from the optical data alone. The alternative is
a competing metric when stress and the gravitational equations
are left open. It need not obey vacuum Einstein dynamics.
Proving the [source and stationarity premises](GRAVITY.md)
on the same regions would restrict such alternatives.

**A sufficient comparison.** Centre the radar times at three
equally spaced events of the released probe. Use half the sum
of send and return times for each event time and half their
difference for x, subtracting a calibrated turnaround. Compare
the same release in a sourced and a reference history. Write
\(y_-,y_0,y_+\) for the measured radius differences, each
within e of its true difference. Suppose b bounds the truncation
and timing error in the numerator of the centred acceleration.
Then
\[
 y_- -2y_0+y_+ + b + 4e < 0
\]
suffices to establish extra inward acceleration. For example,
with exact event times, step D and a bound M on the fourth
derivative of the radius difference, take \(b=MD^4/12\).
[Lean](SkyReadings.lean) verifies the acceleration shift and
the finite error implication. No such free-release comparison
has been identified in these packets. Nor is the equivalent
[finite source implication](GRAVITY.md) complete on this law.

A three-dimensional chart, a wave on that chart and a measured
gravitational response are separate results. No particle
identification or benchmark change follows from this display.
