# Can a home keep less memory and send the same replies?

[Plan](MEMORY_PLAN.md) · [Executable comparison](memory.py) · [Tests](test_memory.py) · [Pairs](memory.json) · [Corners](../hinge_corners/memory.json)

**Six internal numbers suffice. Five cannot reproduce the observed replies with any fixed affine rule in the class below.** Every one of the 420 homes tested on Hinge Pairs, and separately on Hinge Corners, supplies the lower bound. On these Pairs openings the total drops from 3,780 to 2,520 internal numbers. The final law remains open.

## 1 · The shorter rule

Keep the same repair, launch, orientation, packet comparison and contact order. Count only the internal numbers carried from one complete receipt to the next. The nine received words and fixed calibration are available. Let $d$ be the divisor at a home, $r=d-3$, $g$ the gain, $U$ the sum of the three incoming vectors and $K$ the previous slot minus the next. Keep two triples $a,b$. Initially $a$ is the measured launch triple and $b=0$. At launch each external input is also $a$. Compute

$$
m=\frac{U+r a+K b}{d},\qquad
(a',b')=g(b,2m-a).
$$

For each incoming vector $x$ send $g(2m-x)$ with the old sign and slot permutation. No approximation or fitted coefficient is used.

To verify this substitution use the [internal copies and turn](RETENTION.md). If the internal input is $Ra+TRb$, its sum is $ra+Kb$. Its next value is
$gT(2Rm-Ra-TRb)=Ra'+TRb'$. This proves equality from the specified launch for every delivery. The retained square is $r(|a|^2+|b|^2)+2a^TKb$. The representation applies even if some openings never excite all six directions.

## 2a · Why five fail on the measured histories

Allow separate fixed coefficients at every home. Let $u_t$ list all nine incoming numbers. A competitor keeps $k$ real numbers in $z_t$, starts arbitrarily and uses

$$
z_{t+1}=A z_t+B u_t+p,\qquad
m_t=C z_t+D u_t+q .
$$

Any affine rule sending the measured replies has such an output. A neighbour's aligned reply divided by the gain, plus its corresponding input, gives twice $m_t$. This readout adds no register. Eliminate $z_{t+1}$. On consecutive samples form matrices of rows

$$
X_t=(1,u_t,u_{t+1}),\qquad Y_t=(m_t,m_{t+1}).
$$

Every column of $Y$ belongs to the span of the columns of $X$ and the $k$ columns of the current registers. Hence $k\ge\operatorname{rank}[X,Y]-\operatorname{rank}X$. Each home gives six using its own 38 pairs. A single group gives only three. We accept full column rank modulo 241 as a certificate over the reals and otherwise calculate both integer matrix ranks exactly. Tests include a silent sequence, a single evolving register and data whose entries all vanish modulo 241.

This bound allows arbitrary affine dependence on the current words. It counts every value retained from earlier deliveries. It excludes access to earlier words outside the register, a separate clock input and time-dependent coefficients. It gives no lower bound for nonlinear coding or the number of bits. The integers grow with the delivery count.

## 2b · Check every reply and balance

Use the [calibrated comparisons](RETENTION.md) on the first 32 groups of each 40-group opening. Mask the rest before inferring the contacts. Start the shorter rule at the measured launch and pass it no further input from the kernel. Check every outgoing prediction at the receiver and compare the squared strength to the full transfer account. The dimensions above use all replies, separately from forecasting.

| Level | Opening | Original registers on Pairs | Six per home | Held words per law |
|---|---:|---:|---:|---:|
| 0 | 14130308 | 180 | 120 | 1,440 |
| 1 | 14130309 | 744 | 480 | 5,760 |
| 2 | 14130310 | 2,856 | 1,920 | 23,040 |

All 151,200 words per law agree, including 30,240 held after calibration. All 16,800 balances per law agree. The receipts give the root, priority and digest of each actual run, checked by the independent array execution. The names come from the same seeded scramble as the calibration. The control already uses six internal numbers. Shortening storage preserves every measured disagreement between the laws and supplies no new clock or physical energy scale.

```sh
python -B -m model.candidate_laws.hinge_pairs.memory
python -B -m model.candidate_laws.hinge_pairs.memory --control
```
