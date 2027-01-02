# Predict an unread clock's fringe from two local turns

**2a and 2b · OW-26/27 and [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · conditional implication.** On the [seven preparations](SEVEN.md) observer 3 can tell which of three endpoint comparisons to expect at its own receipt 28. At 19 and 40, two series of tangent launches would determine a fraction of a hold on 40's clock. At that shorter hold, an interference measurement with the internal clock left unread predicts a reserved fringe at the full hold. The same fraction can be predicted before any launches from a proposed conversion of signed counts into clock ratios.

This compares two descriptions of the same measured process. The geometric comparison uses the initial motion of light. The quantum comparison uses joint clock and path preparation, a path operation and a spatial fringe. Only the early report and count comparisons have been recorded here. The launch, stationary clock comparison and quantum instruments are premises to test. The [OpenRSI result](https://github.com/OpenRSI-Foundation/physics-commons/issues/15826) and [independent review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16888) motivate testing the predicted contrast with a separate reference. They leave its gravitational measurement open.

[Exact replay](fringe.py) · [Native detector](news.py) · [Visibility calibration](../../clock/VISIBILITY.md) · [Tangent launch](TANGENT.md)

## Register the same trials

Use bounded Level 202 opening 1486, command, route and shift zero, thresholds 113 and 118. Fix priority and repeat separately at the other. Match copies by the grant vector, the reported events and the 104 complete purchases. Label the comparisons a, b, c in order of the **predicted** receipts at 40 per purchase, 144, 147, 150. Use the counts known at 3 after 28 receipts in the first purchase, 129, 132, 135 respectively. At 19 all totals are 198 per purchase. Verify the reports at the endpoints. For a definite triple take rows 7, 2, 1 of the [forecast](SEVEN_PLAN.md). Reserve the other rows as checks within each class. Treat a difference between their physical readings as a failure of pooling. A shared preparation label alone cannot establish equivalence. For unknown funding, [the later count comparison](SIX_CUTS.md) recovers L/R at 3 without a menu or identified boundaries under fixed repetition.

Let $x_i$ be the ratio of proper durations at 19 and 40 on a common stationary interval in preparation i. A change of unit multiplies all three x values by the same constant. No start date or clock at the controller enters. Require that the same ratio apply during the clock holds on the matched copies. Test this separately by comparing repeated identified signals. The whole-block count ratio alone gives no such transfer to shorter holds.

## What the launches determine

Keep the same two supported stations, areal radii and cosmological term in a [static spherical vacuum band](WIDE.md#which-release-does-the-comparison-predict). Allow different nonnegative masses. Measure each dimensionless launch turn P from the initial change in radial direction cosine per local path length divided by the surveyed gradient h. As before $3-2P=(1-3\lambda r^2)/F^2$. The squared lapse $F^2=1-2M/r-\lambda r^2$ is affine in M at each station. Since $x^2$ is proportional to $F_{19}^2/F_{40}^2$, division gives

```math
P_{40}=A+B x^2,\qquad P_{19}=C+D/x^2.
```

The constants do not need to be fitted. Require the uncertainty interval for each turn difference between a and c to exclude zero. If one is constant, for example at $3\lambda r^2=1$, the two-turn calibration below is unavailable. Define the measured weights

```math
u=\frac{P_{40,b}-P_{40,c}}{P_{40,a}-P_{40,c}},\qquad v=\frac{P_{19,b}-P_{19,c}}{P_{19,a}-P_{19,c}}.
```

Assume b lies strictly between a and c in rate. Then $0\lt u,v\lt 1$. Division of the two interpolations determines both relative rates and hence a hold fraction

```math
p=\frac{x_a}{x_b}=\sqrt{v/u},\qquad q=\frac{x_c}{x_b}=\sqrt{(1-v)/(1-u)},\qquad s=\frac{1-q}{p-q}.
```

Require distinct rates. Swapping the two stations as the timing reference changes the required hold fraction. Always time the following protocol at 40. Transport the local radial frames and retain the same assignment of 19 and 40 throughout.

## A quantum prediction with one scan withheld

Use a two-level internal clock prepared in an equal superposition. Split its path, hold one arm near each station and reunite the paths. Set the length of the stationary part to t on 40's own clock. Compare identically prepared copies at holds 0, sT and T. Here zero means identical opening and closing operations with no stationary hold. Use negligible back reaction and independent checks of the gap, reference contrast and arm stability. The arms need to sample the same stationary rates as the signals.

On one arm insert a calibrated relative phase $\theta$ between the two clock levels. This is a clock operation conditional on the arm. A scalar change of the spatial path phase cannot replace it. Leave the clock unread. Compare the squared spatial contrast with a nonzero matched equal-evolution reference. With relative eigenphase $\delta_i(t)$ the ideal normalized squared contrast and two measured quadratures are

```math
W_i(t,\theta)=\left|\frac{1+\exp(i(\delta_i(t)+\theta))}{2}\right|^2,\qquad z_i(t)=(2W_i(t,0)-1)+i(2W_i(t,-\pi/2)-1)=e^{i\delta_i(t)} .
```

Here i in subscripts labels the trial. The imaginary unit has its usual meaning. The equality follows by tracing out the internal clock, adding the two path overlaps with equal weights. It assumes the same independently calibrated external overlap in signal and reference and no input-dependent filtering. Count missing detections on the same registered trials. Check the eigenstates, the balanced inputs and the [reference variation](../../clock/VISIBILITY.md#records-and-test). One contrast alone loses the orientation of the phase.

For a fixed gap assume

```math
\delta_i(t)=d_i+f(t)+\omega x_i t.
```

The unknown offset $d_i$ may differ by preparation. The common function f may include the phase accrued at 40 and even an arbitrary hold-dependent common shift. The last term uses the proper time of the other arm. These assumptions can fail if the path-dependent gap or launch and reunion operations change with both setting and hold.

**Withhold both quadratures on b at T.** Freeze s first. The other five complex readings predict them by

```math
\boxed{z_b(T)=z_b(0)\,z_a(sT)\,\overline{z_a(0)}\,\overline{z_c(sT)}\,z_c(T).}
```

Substitute the phase law. All offsets and the common short-hold phase cancel. The remaining rate is $x_c+s(x_a-x_c)=x_b$. There is no division by a small fringe, phase unwrapping, fitted mass, choice of time origin or estimate of the frequency in this prediction. In particular the predicted squared contrast with no gate is one half of one plus the real part. Comparing a directly to b or through c yields the same relative phase. If the measured rates vary and the gap is nonzero, the exact identity at T and at $\sqrt2 T$ rules out a spurious s due solely to winding by whole cycles. Indeed the same residual slope times these two holds cannot both be nonzero integer multiples of $2\pi$. At finite precision retain possible aliases until the allowed slope and timing errors exclude them.

## Compare two clocks on the same preparation

Let $L/R=198/R$ be the measured count ratio. The [replay](fringe.py) obtains the following exact predictions independently of the local gains. Treat the linear-count comparison as a control restricted to these three settings.

| Proposed x up to common gain | u at 40 | v at 19 | Short hold divided by T |
|---|---:|---:|---:|
| $\sqrt{L/R}$ | $24/49$ | $1/2$ | 0.4923466066 to 0.4923466067 |
| $L/R$ | $57024/117649$ | $99/196$ | $24/49$ |

For the first row this also predicts $2P_{19,b}=P_{19,a}+P_{19,c}$ and $49P_{40,b}=24P_{40,a}+25P_{40,c}$. If all [wide funding](WIDE.md) trials transfer as well, the same endpoint H must turn away on every one of these seven trials. The ratio used in the launch bound is at least $(23/3)(144/198)=184/33$.

**Resolution.** Take both short-hold readings before opening b at T. For a fixed candidate s, project each measured complex number onto the closed unit disk if needed. With errors at most $\epsilon$ on each normalized squared contrast, each complex error is at most $2\sqrt2\epsilon$ by nonexpansion of projection. Telescoping the five factors and including the held-out reading gives a rejection threshold $12\sqrt2\epsilon$ on the complex residual. Use simultaneous uncertainties, including the reference floor. With a shared short hold mistimed by at most $\Delta t$ add an independent upper bound on $|\omega(x_a-x_c)|\Delta t$. Include uncertainty of s times T in that timing error. If the two predicted disks overlap, the comparison may not select a calibration.

As a synthetic resolution control, let the a versus c phase advance at T be 196 cycles. Take zero constant offsets and set the common shift so c gives phase zero at T. The shorter linear hold gives exactly 96 differential cycles and predicts W equal to one at zero gate. The square-root hold lies within $1/14000$ cycle of 96.5 and predicts W below $10^{-7}$. This illustrates both discrimination and the need for phase stability. No such coherence time has been demonstrated on this law.

An uncontrolled extra phase $b_i t$ can mimic any other set of rates by choosing $b_i=\omega(x'_i-x_i)$. The fringe comparison therefore needs an independent bound on differential shifts. It tests joint predictions on a declared domain. It neither derives the supplied two-level instrument nor settles the experimental attribution by itself.

Run **python3 -IBS fringe.py** for the early labels, both conditional weight pairs, exact rational bounds on the hold and the synthetic contrast control.
