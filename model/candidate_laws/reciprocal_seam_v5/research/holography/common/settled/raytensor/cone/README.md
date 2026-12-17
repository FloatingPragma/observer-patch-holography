# Seven source readings and a clock on the light cone

**2a · Measured source comparison.** One extra [recorded sign](BIT.md) at rest predicts the same pressure-sensitive source combination as six tilted measurements plus the rest reading. The original rest alphabet is exactly blind on the independent fair mixture, although the proposed source combination is nonzero. The two tests distinguish what information must reach the clock.

**2b · Einstein comparison.** A small light cone gives a direct clock and area test of the full tensor, without differentiating a fitted radial coordinate. For the stated continuation, the response as a function of area must lie on a straight line. The two existing A,C clocks fail this test on the prescribed sign instrument. Even a spatially uniform change of background curvature and a free common source coefficient cannot remove the two residuals. This excludes that identification of the clock and area. It does not establish that a physical observer in v5 sees a violation of Einstein's equation.

[Plan](PLAN.md) · [Clock reader](reader.py) · [Stopped counts](marks.json) · [Comparisons](comparison.py) · [Bounds](bounds.json) · [Tests](test_reader.py) · [Geometric proof](CONSTRAINT.md) · [Lean implication](Cone.lean) · [Source test](BIT.md)

[Directional sign test](DIPOLE.md) · [Nonlinear clock and small-ball theorem](../matter/POLE.md) · [Entropy balance at finite drive](../matter/BALANCE.md)

## One observation that can decide the inference

An emitter labels two successive narrow pulses by its own proper clock $u$. The receivers compare their proper arrival interval with the emission interval, giving the rate $N$. For a small pencil let $A$ be the transverse area at reception per solid angle **at emission**, in units of $a^2$ for the supplied background radius $a$. The full-sky mean of $A$ is the shell area divided by $4\pi a^2$. Fix the direction and the area radius of the pencil during successive pulses, or measure and correct its drift. Work before caustics. The reference chart has $A=r^2$ and $N^2=1-r^2$.

Measure both signs of a small source variation. With a bar for the angular mean, define
$$
 H(r)=\frac{\delta\overline{(N^2+A-1)}}{2r^2}.
$$
A first-order displacement common to the pulses changes the two terms by $-2r\,\delta r$ and $+2r\,\delta r$. It cancels. A velocity between pulses does **not** cancel. Subtract $\partial_u\delta\bar A/(2r^3)$ from $H$ when it is present. The clock comparison does not need a synchronization convention for the receiver offsets.

The [null hypersurface calculation](CONSTRAINT.md) gives, at the tip,
$$
 6 H_n(0)=\delta(\mathrm{Ric}-3g)(n,n)
   =J(n,n)+\operatorname{tr}_g J/2,\qquad J=\delta(G+3g).
$$
All lengths here are in unit-radius coordinates and the frame varies to remain orthonormal. The first equality uses regularity and the central proper clock. No material field equation is needed. The radial constraint method is related to [Mädler and Winicour, equations 26–30](https://www.scholarpedia.org/article/Bondi-Sachs_Formalism). The local proof includes the positive cosmological term and its choice of proper time.

For any independently determined normal source $S=8\pi G_N\,\delta T$ in the same units, compare $6H_n(0)$ with $S(n,n)+\operatorname{tr}_gS/2$. Agreement in the [ten v5 directions](../../scopes/Window.lean) implies $J=S$ at that event. [Cone.einstein](Cone.lean) uses the OPH ten-normal bound and involutivity of trace reversal. It takes the geometric limit above as a hypothesis. With total input discrepancies bounded by $\epsilon$ in each contraction the component errors in the trace-reversed tensor are at most $41\epsilon/9$. Trace reversal in the common orthonormal frame increases this by at most a factor two, since each diagonal output is a signed sum of four halves. A shrinking-cone limit needs errors below the $r^2$ signal scale and a drift correction at the stated precision.

For the distinction between a null cone and a clock interval on successive cones, [an exact local counterexample](../matter/SHELLS.md) keeps the induced geometry on the first cone and changes the answer on the next. At finite source amplitude the [paired clock conditions](../matter/REVERSAL.md) test the full scalar model.

## Check the source first

For the rest clock there is a shorter prediction. Let $s_0$ be the rest contraction and $s_1,\ldots,s_6$ the contractions at the three opposite pairs of axial tilts $(5/4,\pm3 e_i/4)$. Adding a pair cancels its mixed time-space term. Recovering the three spatial diagonal entries gives
$$
 U=\tfrac49\sum_{i=1}^6 s_i-\tfrac{11}{3}s_0 .
$$
[Cone.pressure and mixture](Cone.lean) show why $s_0=0$ does not require $U=0$. In the [signed activation calibration](../COMPLETION.md) let $s_i=|b_i|^2$, $E=p(n)$, $B_0=|b|^2$ at the target normal and $C$ the overall source coefficient. Then $U=(3E^2-B_0)/2$. At the [two-bank conversion](../SCREEN.md#the-remaining-physical-comparison) $C=4/(21\pi)$. A positive sign or a radial profile alone establishes no such conversion.

If the [specified signed tensor](../REGION.md) also describes the source on the emitted cone, the [two radial constraints](CONSTRAINT.md) give
$$
 H(r)=\frac{C}{4}\left[(1+r^2)E^2-(1-r^2)B_0/3\right]
 =\frac{C}{6}\left[(1+r^2)U+r^2s_0\right].
$$
The intercept follows from the tip theorem alone. The full straight line uses the cone continuation. For an Einstein equation with an additional constant cosmological variation, the term $-\delta\Lambda\,g$ adds a constant to $H$. The interior test below eliminates slope and intercept. Thus it does not require fitting or supplying either constant. It still requires the profile and a proper geometry.

As a direct check in the [conformal representative](../COMPLETION.md), the outgoing de Sitter chart has $X=(\sinh u+r\cosh u,r\omega,\cosh u+r\sinh u)$. At $u=0$ its central tangent is the rest normal. In a tilted cut transform the spatial triple and time by its boost. For $\phi=-\alpha s B^2/7$ in $e^{2\epsilon\phi}g$, an endpoint of fixed area radius $r$ moves to coordinate $r(1-\epsilon\phi)$. Writing $\beta=b\cdot\omega$, the directional response is
$$
 (\phi-r\partial_u\phi)/r^2
 =\frac{\alpha}{7}\big[2E(E+\beta)-(1-r^2)(E+\beta)^2\big].
$$
Averaging gives the displayed prediction for $C=4\alpha/7$. [Direct integration of moving endpoints](optics.py) and [its controls](test_optics.py) check 96 cases within $3.2\cdot10^{-8}$. Freezing a coordinate radius instead of the received area reverses a forecast from $+.32549$ to $-.36571$. A pure coordinate term disappears once the emitter, direction and endpoints are consistently transported.

**Angular scope.** The analytic full-sky derivative of the proposed statistical reader is quadratic in the bearing. Its six axial questions give the exact mean. The [twelve-direction verification](sky.py) checks that the average of the entire admission operator is unchanged. General smooth vacuum perturbations of the physical metric need not share that property. The [explicit vacuum control](CONSTRAINT.md#explicit-vacuum-control-for-the-six-axes) changes a six-axis reading by .00228624 at $r=4/5$, yet leaves the true mean unchanged. Twelve icosahedral directions remove that particular bias. [Tests](test_sky.py) also show the twelve-direction rule misses higher moments. Interpret the finite test for the specified family or for **all bearings** of the calibrated sign prescription in its mathematical extension. Six sampled physical directions alone could not exclude an arbitrary additional vacuum mode.

## Two clocks on the same apertures

Use H (1600534556), A (1600534730) and C (1600534731) on v5 World, fork 204, job `20261216-v5-r13952-02`, shot 0. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The opening is archived. These are aggregate simulated follow-ups on fresh copies. H takes the [paired marks](../PAIRS.md) for a rest ray with $b=(.6,.8,0)$, the independent fair mixture and a control that independently reassigns the pilot delivered to the gate. Use both signs of $\epsilon=\pm1/36$.

At $y=r\omega$ use the [two-sign gate](../UNIFORM.md), with admission probability $7/32$. On accepted offers the active probability is $p_y=1/2+\epsilon q_y$, with
$$
 q_y=(|b|^2/6-(b\cdot y)^2)/28 .
$$
The sign of a random walk at its first exit from $(-4,4)$ decides the [receiver shutter](../LOCAL.md). Thin by the relative clock rate $\hat c$ on a separate reference tape, returning a fair answer otherwise. Thus the opening probability on a completed shutter is
$$
 Q_y=\tfrac12+\hat c\left[\frac{p_y^4}{p_y^4+(1-p_y)^4}-\tfrac12\right].
$$
Only completed shutters count as primary opportunities for the comparison below. At reference there are 16 nonzero increments on average, hence 32 accepted offers because half the receiving questions hold the tally fixed. The gate and tally costs are separate from the clock. Neither count is elapsed time. Use $A_y=2r^2Q_y$ from the calibrated transverse information metric. This identification with received area is a hypothesis under test.

For the clock choose a fresh uniform axial bearing each time, orienting polar answers outwards. Then admission has probability $\bar Q$, the six-axis mean. On a hit, a fresh longitudinal A,C comparison has mean sign $r$. Pair successive admitted copies. Run the [AC renewal](../../skytime/README.md) until the polar signs disagree or the transverse fair tallies return to equality. Attribute a tie to disagreement when both fire. The disagreement probability is $d=(1-r^2)/2$. Conditional on $j$ previously survived comparisons, the return probability in the other branch is $1/(2j+2)$. The expected number of pairs until a tick is $1/\sqrt d$. The chance of terminal disagreement is $d/\sqrt d=\sqrt d$.

With $c=\sqrt{1-r^2}$, the relative rates per admitted pair and per primary are therefore $N_{\rm adm}=c$ and $N_{\rm primary}=c\,\bar Q/Q_0$, where $Q_0$ uses the same intervention at the centre. The latter includes all missed shutters. At first order averaging the squared rate per direction or squaring the averaged rate gives the same answer. The finite counts use the pooled polar protocol. No transmitted pulses, measured shell drift or independently calibrated proper durations enter these simulations.

## A test independent of the absolute coupling

At the ideal training calibration $Q'_y=4c q_y$. For the ray $\bar h=\overline{Q'_y}=c(1-2r^2)/42$, $h_0=1/42$. More generally let $N=c f(\bar Q)/f(Q_0)$ with one positive differentiable function common to all apertures. Its logarithmic derivative at reference is $\lambda=f'(1/2)/(2f(1/2))$. Thus
$$
 H_\lambda=\bar h+2\lambda c^2(\bar h-h_0)/r^2 .
$$
The measured clocks use $\lambda=0,1$. Require each interior reading to lie on the line through the two extremes in $r^2$. [Exact fractions](comparison.py) give two incompatible requirements on the same $\lambda$,
$$
 9339008/13282641,\qquad 6268472/8579169 .
$$
This rules out the entire specified family of scalar adjustments. For the mixture the rest reader has $\bar h=h_0=0$ regardless of the source pressure measured by the [other observers](BIT.md). A different source continuation, a clock using additional records or a different identification of area can escape these tests.

## Counts and uncertainty

The [independent source estimate](comparison.py) recomputes $s_i=48\sum_v w_v(1/2-|v|^2)\widehat F_i(v)$ from the first seven second banks of the [earlier counts](../receipt.json), keeping every post-herald miss. Apply the [original Bernstein bounds](../README.md#statistical-scope-and-replay) at exponent 26 and sum their widths with absolute coefficients. At $C=4/(21\pi)$ the independent forecasts at the centre and $4/5$ are $.010035\pm.002390$ and $.022946\pm.003749$ for the ray, $.015328\pm.002390$ and $.025108\pm.003749$ for the mixture.

The table gives the **secant** $(\overline{N_+^2+A_+}-\overline{N_-^2+A_-})/(4r^2|\epsilon|)$ for the ray.

| $r$ | Per admitted pair | Per primary |
|---|---:|---:|
| $7/25$ | .019268 [.018968, .019568] | −.087359 [−.088063, −.086655] |
| $8/17$ | .011712 [.011612, .011813] | −.073415 [−.073636, −.073195] |
| $20/29$ | .000840 [.000799, .000881] | −.049809 [−.049888, −.049730] |
| $4/5$ | −.004000 [−.004028, −.003973] | −.035285 [−.035332, −.035239] |

At $20/29$ the deviations from interpolation are [−.002118, −.001823] and [+.000401, +.001035]. At $8/17$ the primary deviation is unresolved. Both controls include zero at all four settings. An independent calculation of the gate secant at the recorded training rates differs from the ideal tangent by less than $2\cdot10^{-6}$ in every ray cell. The derivative exclusion uses the analytic gate equations. Finite endpoint measurements alone cannot bound every nonlinear continuation.

Seed 202612171517. Use $L=2^{48}$ virtual trials per fraction, sampled by grouped binomial, negative-binomial and renewal laws. Five training tapes and $3\cdot2\cdot5$ settings with six area, one admission and one termination fraction each make 245 fractions. Hoeffding half-width $\sqrt{32/(2L)}$ gives joint exception at most $490e^{-32}<7\cdot10^{-12}$ for the stated sampling model. Propagate endpoints through the positive ratios and the signed differences. The interval for a new tape is conditional on the training it received. The fourth column of each saved estimate uses the direct counts of ticks, pairs and misses as a cross-check. This sampling bound excludes systematics of the assigned geometry, source calibration and simulated apparatus.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled
.venv/bin/python -B -W error -m "$m.raytensor.cone.reader"
.venv/bin/python -B -W error -m "$m.raytensor.cone.comparison"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.raytensor.cone.test_reader" "$m.raytensor.cone.test_optics" "$m.raytensor.cone.test_sky" "$m.raytensor.cone.test_bit"
.venv/bin/python -B -m "$m.scopes.verify"
~~~

[Lean verification driver](../../scopes/verify.py) · [Independent field model](../matter/README.md) · [Electric clock comparison](../clockpath/README.md) · [Entropy normalization](../unitscale/README.md)
