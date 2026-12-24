# Could the same repairs supply the energy of the interior?

**Only with further assumptions about its source.** Two smooth
fillings of the ball agree on all 159,888 tested scalar reports.
One assigns over 500 times the available energy at one measured
cut. The other removes that large cost. A smaller discrepancy
survives **every** change of the second coordinate in a specified
family. The [electric comparison](FLOOR.md) repeats on a separate
96 spheres. These results concern the calibration of the field.
The repairs, delivered readings and their two-band predictions stand.

[Work plan](WORK_PLAN.md) · [Loop plan](LOOP_PLAN.md) ·
[Work readings](work.json) · [Loop readings](loop.json) ·
[Algebra](Work.lean) · [Replay](REPLAY.md)

## 1 · What a receiver can compare

Use the [28 complete Spindle settlements](README.md) and the 12
other L2 [clock settlements](../causal_clock/records.py). The
[manifests](loop.json) identify each preparation. Receivers 0 and
319 compare their common active deliveries after settlement.
Count the same report once. The clock is an active origin write,
with modular increment $\pi/(6\log 3)$ under the Spindle reference.
Keep the [alignment and bearings](WAVE.md). This comparison uses
6,622 adjacent closing and opening pairs on 40 separate spheres.
No observer has the pooled sample.

Take $f$ to be the gain at the lower address. Check both ends of
each transfer. Denote the two opening meters' average by $O$, the
closing by $C$ and the first real loop traces by $R_3,R_2$. Keep
**all** edges and corners for the source. Use the [action](../../unison_loom/ACTION.md)
inherited by Spindle, with step $h=1/3$, central generator of
squared norm $1/6$ and corner weights $a_i=6/\deg i$. The two
work estimates through a given closing are

$$
\widehat V_0=\sum_i a_i(1-(R_{3i}+R_{2i})/5),\qquad
\widehat W_f=\sum_t f_t\cdot(2O_t+f_t)/12,\qquad
\widehat W_m=\sum_t f_t\cdot(O_t+C_t)/12.
$$

The first prices the kick before the gradient. The second uses
the mean of the two endpoints. **Hypothesis under test.** The
field can spend the entire initial loop potential plus this net
work, with no further reservoir. This is an additional restriction.
Spindle has no such conservation theorem. In particular the
controller and wall drive have no separate measured price here.

Under the declared Gaussian detector law, condition on the opening
differences, layout and initial loads. These determine the transfers
and stop. The averages and closings each have independent noise
of variance 3. The three estimates above have variances
$6\|a\|^2/25$, $\sum\|f_t\|^2/12$ and $\sum\|f_t\|^2/24$.
The absolute ceiling on $V_0$ is $2\sum a_i=328.8$.

## 2a · Why the cost depends on whole turns

Write $P$ for the projected electric signal and $X$ for the
accumulated central angle. The free part of a mode sends
$P'=P-hk^2 X,\ X'=X+hP'$. Let its measured mesh phase be
$\theta=2\arcsin(hk/2)$ and set $\varphi=\theta+2\pi n$.
Use the area form $dX\wedge dP/6$ of the central action, a
positive quadratic oscillator, constant generator between
kicks and the same step $h$. These choices identify the price
of the field with the price of the repairs. They are hypotheses.

Indeed for this free map $M$, the oscillator generator is
$\varphi(M-\cos\theta\,I)/(h\sin\theta)$. Any real linear
generator commutes with $M$ and hence is a combination of $I$
and $M$ since the eigenvalues are distinct. Its trace vanishes
and positivity with this orientation requires $n\ge0$. Using
$B=k\sqrt{\varphi/\sin\theta}$, $Q=P/B$, $\Pi=B(hP/2-X)$ gives

$$
E=\frac{\Pi^2+(\varphi/h)^2 Q^2}{12}
=\frac{\varphi}{12\sin\theta}
\left[(1-h^2 k^2/4)P^2+(kX-hkP/2)^2\right].
$$

Sum over the eight real components. In the [massless ball](WAVE.md)
this equals $(v/h)^2 E_{\rm ball}/6$ for unit radial norms.
It assumes the detector measures these **mode amplitudes**.
A boundary trace with several unresolved radial contributions
uses a different energy comparison.

### Two ways to account for the magnetic reading

The observed loop combination has signal $G=kX+m$. Use either
$X$ or $Z=G/k$. For $X$ the momentum kick before the free map
is $J-hkm$, where $J$ is the projected gain. For $Z$ it is
$J$ alone. This fixes $Z$ uniquely for a given $G$ if the same
free momentum equation applies. After the free step translate
$Z$ by $(m_{t+1}-m_t)/k$. Both descriptions give the same
openings, loops and closings algebraically. The [two calculations](loop.py)
agree to $3\times10^{-13}$ across the 40 histories. The
translation can do work. There is no evidence here that it is free.

There is a direct test for this extra drive. In disjoint pairs of
loops starting at odd labels use $G_{t+1}-G_t-hkP'_t$, estimating
$P'_t$ with the paired meters. Its variance is
$6\alpha+1.5(hk)^2$ with the [loop factor](../../unison_loom/relativity.py)
$\alpha$. Project the whitened readings onto the unit direction
forecast from the preparation and comparisons. The absolute
normal score exceeds 3.89059 on 21 of 28 and 6 of 12 histories.
The independent difference of the electric meters gives zero
alarms. The upper tail of the undirected sum of squares gives
zero detections. The five tails per history share 1% risk.
The direction supplied by the nonlinear prediction matters.

### Cost from the noisy meters

Use the paired electric reading $y_t=(C_t+O_{t+1})/2$ in each
mode, after projection. With $X_0$ from the opening difference,
the two estimates of the second term before squaring are

$$
A_t=kX_0+hk(\sum_{s<t}y_s+y_t/2),\qquad
L_t=\widehat G_{t+1}-hk y_t/2 .
$$

Their variances at closing $t\ge1$ are $1.5(hk)^2(t-3/4)$
and $3\alpha+1.5(hk/2)^2$. Use chi radii separately for each
angular degree on $y,A,L$. For the 5,655 original cuts allow
[one tail](work.py) of $0.01/(10\times5655+4\times28)$
for each norm, each end of both work intervals, the opening
potential and the opening electric blank. Use the same tail
in a separate family on the 967 remaining cuts. All blanks
pass. Take the larger work upper limit at every cut. Count
histories with at least one lower energy limit above this allowance.

| Whole turns | Accumulated, 28 | With maximum opening | Accumulated, 12 | With maximum opening | Direct loop, 40 |
|---|---:|---:|---:|---:|---:|
| 0, 0 | 4 | 2 | 0 | 0 | 0 |
| 1, 1 | 21 | 19 | 10 | 9 | 0 |
| 2, 3 | 25 | 22 | 12 | 11 | 0 |

Both lower-turn rows are oscillator controls. At closing 700 of
L2-741175 the last row requires at least 236,914 against at most
443.46. For a mixture $rA+(1-r)L$ in the energy norm the reverse
triangle inequality gives
$r(\|A\|_{\rm low}+\|L\|_{\rm high})\le
\sqrt{\mathrm{budget}-E_{P,\rm low}}+\|L\|_{\rm high}$.
Closing 699 on that sphere requires $r\le0.10260$ if the
price hypothesis holds. The looser direct loop bound motivates
the [coordinate-independent test](FLOOR.md).

### Does the nonlinear energy correction cover the difference?

This part is a calculation from the delivered controls using
the full connection. Its kinetic cost is **not a measured meter**.
Let $F$ be the matrix electric field, $g$ the loop gradient,
$K=\|F\|^2/2$ and $H_*=K+V-h\langle F,g\rangle/2$. The
update $F'=F+fY-hg$ gives exactly

$$
\Delta H_* = W_{m,\mathrm{step}} +
\Delta V-h\langle F',g+g'\rangle/2 .
$$

The largest absolute accumulated remainder is 10.452 or less.
For the direct loop the conditional mode cost exceeds $K+V$
on 20 of 40 histories, $H_*$ on 26 and the larger net allowance
on 23. At closing 13 of L2-730098 the ratios are 1.679, 1.828
and 1.801 respectively. The accumulated-angle forecast exceeds
each on all 40. Long nonlinear forecasts depend on arithmetic.
The independent comparison of the first 24 pairs is in the
[electric test](FLOOR.md).

## 2b · What remains of the volume prediction?

Keep the same conformal scalar and conditional Einstein premise.
For the direct loop, apply the [two-group test](../wall_balance/order.py)
to the whitened electric and loop readings in the diagonal basis
of the [volume form](measure.py). Compare the upper fifth of
one half with the lower fifth of the other, selected by forecast.
With cutoff $\log(80/0.01)$, 9 of 40 histories show a rise and
7 a fall. Three show both on different cuts. For L2-761203
only the fall resolves. The calculated maximum $D_1$ changes
from 171.38 to 0.4461 or less under this change of coordinate.
This is a comparison at fixed area. Neither calculation measures
the gravitational coupling.

A budget can bound the [missed radial wave](VOLUME.md#one-wave-the-instrument-misses).
For a massless field with no monopole and $\beta\ge0$, integrate
the improvement by parts in the unit ball to obtain

$$
4D_1=\tfrac12\int(1-r^2)(\phi_u^2+|\nabla\phi|^2)
+\int\phi^2-\tfrac13\int_{\partial B}\phi^2\le E_{\rm ball}.
$$

The omitted weighted gradient satisfies
$\int r^2|\nabla\phi|^2\ge2\int\phi^2$ by the angular spectrum.
Hence on the original calibration $D_1\le6(h/v)^2\mathrm{budget}/4$.
The first cut of L2-761203 gives at most 0.961. This removes the
example with 196.04 **only if** the price hypothesis holds.
That same hypothesis fails for the accumulated wave on this sphere.
It cannot be used to establish the sign of growth. An independent
price for the drive or a record sensitive to interior stress would
distinguish these readings.
