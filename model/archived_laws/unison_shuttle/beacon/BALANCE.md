# A distant electric signal after removing local potentials

**All five settled surveys resolve a changing circulation.**
The signal survives on rings whose homes made no transfers
throughout the test window. On that smaller set only one
survey resolves all four changes to the selected source term.

[Plan](BALANCE_PLAN.md) · [Reader](balance.py) · [All tests](balance.json)
· [Controls](test_balance.py) · [Finite proof](Balance.lean)

## 1 · What the homes report

Use the [four early transfers](BEACON.md) and the [fifth
settlement](FRESH.md). This follow-up was specified after
seeing the earlier far scores on those histories. Use both
receivers' copies of each shared survey after seal. Compare
origin labels assuming alignment, with $\pi/(6\log 3)$ per
active write. Use opening means 33 through 64 writes after
the transfer. A far ring has every edge at least 12 screen
steps away by the [earlier convention](BEACON.md#2b--where-and-when-the-contrast-is-resolved).

Keep one set of rings fixed through all 32 openings. For
the quiet subset, check each supporting home on **all**
its sides for every preceding write, delays 32 through 63.
Any transfer excludes the ring. A home can have a constant
nonunit load. Earlier motion and nearby activity remain possible.

## 2a · What cancels exactly

Let $A$ carry oriented ring weights to edges and $D$ take
the signed sum of incident edge readings at each home.
The recorded sides give $DA=0$. For difference $d$ between
the full and alternative predictions, round $1024 A^\top d_t$
to integer weights $u_t$ on the chosen rings, zero elsewhere.
Use $d=p$, the full prediction, to test the zero alternative.
For each label $t$ form

$$
w_t=A\left(32u_t-\sum_s u_s\right).
$$

The reader checks $Dw_t=0$ and $\sum_t w_t=0$ exactly.
In particular, for **any** time-independent meter offset
$b$ and time-varying home values $\phi_t$,

$$
\sum_t w_t^\top(Y_t-b-D^\top\phi_t)=\sum_t w_t^\top Y_t=C .
$$

Combine each edge opening's repeated appearances before
computing $B=\sum_t\|w_t\|^2$. Under the [calibrated
instrument](../cycles/METHOD.md), conditioning on preparation,
opening differences and steering errors fixes the currents,
masks and weights. The opening means retain independent
variance 3. The standard error is $\sqrt{3B}$. The two
copies of the history check the calculation. They supply
only one set of opening errors.

Each column after the edge count gives the signed error of
an alternative in its own contrast, rounded to two decimals.
Use a two-sided cutoff 4.05563 for 200 tests at 1% total error
within this retrospective family. Both calculations agree
to the precision shown. The largest absolute discrepancy
with the recorded prediction is below 1.80 standard errors.
The numerical forecast gaps are below 0.000002 in joint
detector error units.

| Start | Rings | Edges | Zero | Omit | Early | Late | Reverse |
|---|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 281 | 881 | 42.89 | 11.08 | 9.88 | 8.97 | 13.30 |
| 818010 | 281 | 881 | 37.34 | 12.56 | 9.83 | 10.09 | 13.61 |
| 919006 | 281 | 881 | 39.64 | 13.56 | 11.62 | 11.04 | 15.14 |
| 1020040 | 281 | 881 | 44.32 | 14.98 | 10.98 | 10.96 | 15.35 |
| 1130007 | 246 | 782 | 41.28 | 11.54 | 9.37 | 7.61 | 13.93 |
| 717002 quiet | 26 | 115 | 12.71 | 4.64 | 3.50 | 3.50 | 5.37 |
| 818010 quiet | 70 | 278 | 17.63 | 10.42 | 6.67 | 8.78 | 10.01 |
| 919006 quiet | 38 | 165 | 14.83 | 3.13 | 1.15 | 2.49 | 3.49 |
| 1020040 quiet | 42 | 185 | 16.42 | 2.56 | 1.05 | 0.65 | 4.14 |
| 1130007 quiet | 40 | 159 | 16.79 | 4.99 | 2.09 | 3.48 | 6.04 |

Every far group distinguishes all four changes. In the quiet
subset, 919006 resolves only the existence of a signal.
On 1130007 quiet rings distinguish the sign and omission,
leaving one-write changes unresolved. Other currents enter
the predictions. These comparisons cannot assign the entire
contrast to one moving charge.

## 2b · What the measured premise gives

Use the weight for zero, $L=C-4.055627\sqrt{3B}>0$.
For the ideal opening signal after the two subtractions,
[the finite bound](Balance.lean) gives $\sum_i\mu_i^2\ge L^2/B$
on the joint coverage event. This holds uniformly over those
offsets and home potentials. Drifting edge calibrations with
nonzero circulation remain a distinct alternative.

If this same signal represents physical flux $e\mu_i$ through
positive areas $a_i$, with positive $e,\kappa$, require
$E_i\ge(e\mu_i)^2/(2a_i)$ for the aperture energy integral
and $F_i\ge4\kappa E_i/3$ for integrated mean focusing over
six opposite null directions. Then [Shuttle.Focus.fixed](../propagation/Focus.lean)
gives $\sum_i a_i F_i/(\kappa e^2)\ge 2L^2/(3B)$. These are
separate cuts, with no claim of simultaneity. The table uses
the smaller bound from the two methods, rounded down.

| Start | Quiet squared signal | Conditional quiet focusing ratio |
|---|---:|---:|
| 717002 | 224 | 149 |
| 818010 | 552 | 368 |
| 919006 | 348 | 232 |
| 1020040 | 458 | 305 |
| 1130007 | 486 | 324 |

The [physical premises](../propagation/FOCUS.md#2b--which-light-readings-follow-conditionally)
remain open. In particular removing potential differences
is a detector control. A physical electric field can itself
have a potential component. Use the contrast on the full
calibrated signal when that component is physical. No ratio
in the table is a measurement of gravitational focusing.
