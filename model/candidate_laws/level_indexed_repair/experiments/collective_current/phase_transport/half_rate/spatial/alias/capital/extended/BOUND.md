# Which energy zeros are possible?

**2a · OW-03 and OW-30.** On the first/opposite trials the [minimum orders](README.md) cost 66, 67 and 68 grants for zero, one and two changes of sign across the three readers. The [no-launch and double-launch controls](reference/README.md) both cost **68**. Taking either as the zero makes the two-change trial free. Counting savings gives 2, 1 and 0. Neither direction of conversion can give three positive energies of one massive excitation.

That comparison uses the measured budgets. It does not establish that either control is a physical vacuum. The [larger comparison](forecast/transfer/balance/ten/README.md) also gives 68 on a single first or opposite launch at the left with the other two readers blank. The total does not count launches. Can another whole-grant reference work? The following test allows missed turns, independent initial phases and only binary signs.

## What the signs permit

Supply the [equally spaced dates](../../dates/README.md) on the bounded Level 202 experiment. Let $T$ separate successive primary marks. For each of the three classes suppose that the central reading is the sign of a single cosine of frequency $\omega_i$, with nonzero amplitude and no zero hits. Its initial phase is free in every trial. The proposed energies satisfy $E_i=\hbar\omega_i$. A common positive number of quanta merely rescales the conversion below. A number that changes with preparation is outside this test. An increasing affine price with zero at $C_*$ requires

$$
h_i=\omega_i T/\pi=\alpha(z+i),\qquad z=66-C_*>0,\quad \alpha>0,\quad i=0,1,2.
$$

At $N=6$ primary marks the sign alternates. Each intervening mark halfway to the next primary repeats the preceding sign, including the final half interval. In units of $\pi$, subtract one half turn per primary interval to undo the alternating signs. All the resulting phases must fit in a common open semicircle.

Write $h=H+\delta$ with $H$ the nearest odd integer. The corrected primary phases step by $\delta$ modulo two. Inside an interval of length one the step cannot wrap, so $(N-1)|\delta|<1$. The intervening phases differ from the primary phases by $\sigma/2+\delta/2$ modulo two, with $\sigma=1$ for $H=1$ modulo four and $-1$ otherwise. This lies strictly between −1 and 1. The two trains fit together exactly when

$$
(N-1)|\delta|+\tfrac12|\sigma+\delta|<1.
$$

In particular $|\delta|<1/(2N-3)$. This bound does not assume that the first return is the fundamental.

## A sharp whole-grant test

Write $H_i$ for the three nearest odd integers. Since the $h_i$ have zero second difference, the even integer $H_2-2H_1+H_0$ has magnitude strictly less than $4/(2N-3)$ and must vanish. Thus $D=H_1-H_0$ is even and $H_2=H_0+2D$. The exact price relation $(z+2)h_0=zh_2$ implies

$$
|H_0-zD| < \frac{z+1}{2N-3}.
$$

For integer $z$ the left side is at least one. With six pairs **every whole-grant rest excess from 1 through 8 fails**. For a decreasing price the same argument applies in reversed class order with the reference above 68. If exact odd harmonics are assumed, every positive integer fails. A fractional zero could still work. For instance the [alternative fit](../../page_sum/README.md) with harmonics 1, 9 and 17 requires $z=1/8$, hence $C_*=65.875$. Neither measured reference gives that number.

The sign bound is sharp for this test alone. At every integer $z\ge9$, choose $\alpha$ strictly between $(1-1/9)/z$ and $(1+1/11)/(z+2)$. All three frequencies then lie within the permitted band around one. This constructs a fit to the signs. It supplies neither a direction of propagation nor a rest energy. On a different clock, with a different detector threshold, several simultaneous modes or a nonlinear energy reading, the test has to be redone.

Run `python3 -IBS bound.py` for the prices, observed signs and exact rational bounds.
