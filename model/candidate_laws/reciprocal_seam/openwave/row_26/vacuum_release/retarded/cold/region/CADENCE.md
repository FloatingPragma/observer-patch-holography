# Can a clock select the missing normalization?

Use the [history after the identical drive](../source/history/after/NOTE.md) with the additional charge report. At the two finite waits this gives 2.62447 and 12.34980 conditional nats per pitch, per unit opening work and per unit drive rate, on matched addresses. The ratio to the trial ball prediction changes from 0.341 to 1.605. To avoid relying on a transient, take the drive derivative first on the regular plane and then the scaled smooth waits of that experiment.

## Which speed?

Suppose the projected work $W$ is an angular frequency in the exposure hand and the paired field calendar assigns $\epsilon$ exposure per comparison on the plateau. Suppose the regular pitch and $c=1/\sqrt6$ pitches per comparison are physical. The energy contrast in inverse length would then be $\epsilon\Delta W/c$ to first order. The [ball law](../../../../../experiments/modular_monopole/README.md) requires the paired entropy slope per unit drive rate and unit matched work to be $\pi/c=7.6953$. This tests these identifications. Neither a dependency rank nor an arbitrary synchronization fixes a proper clock.

Write $g$ for the late conditional slope per unit signed work per rate at four alternating readings per pitch. The charge and prefix contribute bounded intercepts here. At $g>12.74$ this fixed rail program overshoots. Alternatively let a separate round trip at the field speed set the number of records. Book one alternation per $k$ comparisons. The count is $2R/(kc)+O(1)$, so the slope becomes $g/(2kc)$. Matching the first law requires $g=2\pi k$, independently of $c$. The speed cancels because both the work and the return use the same clock. The bounds below put $g/(2\pi)$ strictly between 2 and 3. Thus **every constant positive integer spacing fails**. This maps parked material measurements to a separate clock, with no field advance interleaved. A chosen noninteger mean interval could match the number by construction. An independent selection and a common regional entropy would still be needed.

## Sharpening the late bound

Use the [spectral estimate](../source/history/after/NOTE.md) and its notation. For two independent uniform angles $u,v$ let $f(u)=4\sin^2(u/2)$ and $\lambda=f(u)+f(v)+f(u-v)$. By symmetry $M=d_0=\mathbb E[(\lambda(1-\lambda/36))^{-1/2}]/108$. Each pair of the three angles is uniform on its torus. Apply convexity of $x^{-1/2}$ to the average of the three pair sums, and $f(u)\ge4u^2/\pi^2$ on the centred interval. Integration over the square gives

$$
 \mathbb E\lambda^{-1/2}\le\sqrt{2/3}\,\mathbb E(f(u)+f(v))^{-1/2}
 \le \sqrt{2/3}\,\operatorname{asinh}(1).
$$

The chord on $0\le\lambda\le9$ bounds $(1-\lambda/36)^{-1/2}$ from above by $1+(2/\sqrt3-1)\lambda/9$. Since $\mathbb E\sqrt\lambda\le\sqrt6$, we get $M<0.00706$. With $h=h(1/4)$ in nats, $x=24M$, $y=\tfrac12\cot(1/81)$ and the earlier remainder bound $0.214$,

$$
 12.74 < \frac{2h}{3} e^{-x}\left(y-\frac{x^3\tan(1/81)}{12}-0.214\right)
 \le g \le \frac{2h}{3}(y+0.214)<15.27 .
$$

For example $0.5623<h<0.5624$, $40.49<y<40.5$, $e^{-0.16944}>0.8441$, and $\tan(1/81)<0.013$ suffice. The computation uses the earlier conservative remainder even after improving $M$. [Replay](cadence.py) · [Numbers](cadence.json) · [Lean implication integerPeriod](Region.lean). The spectral analysis is analytic and the Lean proof handles the resulting interval implication.
