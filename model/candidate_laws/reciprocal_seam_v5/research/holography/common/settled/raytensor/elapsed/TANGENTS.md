# What survives an unknown common clock rate?

[Measured rates](README.md) · [Prediction from two records](tangents.py) ·
[Checks](test_elapsed.py) · [Rulers](../centred/README.md)

## 2a · Six identical clock laws

Use the [same registration](PLAN.md) and common gain 7/128.
In graph coordinates the event $Y=(0,0,1/2,0)$ lies on six of
the eleven through-origin spatial cuts. Their normals $n=(t,w)$
have $w_y=0$. Each has the same local triple $y=(0,1/2,0)$,
since the boost leaves that triple fixed. With $P=(1,3/5,4/5,0)$
the linear functional of the sharp preparation, $B=P(Y)=2/5$.
The centrally referenced binary displacement is
$v=-EB^2/28$ for all six.

Allow the observer the ordered pilot admission flags, both binary
answers of each confirmation, the masking flags, the A,C comparisons
and the H,Y terminal charge readings. Discard addresses, raw scores,
filter histories and frame labels. At fixed drive all six give the
**same law** on these records. The admission probability is 7/32.
In a fresh sequence the count of failures is independent of the
accepted answer. Both binary probabilities are fixed by $v$, and
all subsequent masking, transverse returns and charge responses
use identical kernels. Induction therefore gives the same law at
every finite stop, including adaptive comparisons on that interface.

The [checks](test_elapsed.py) contract the registered pilot rule
on all six filters. Only the rest case uses new charge banks.
An unmasked score, a directional preparation cost or a separate
path measurement could distinguish the cuts. Agreement of the
reduced tapes cannot establish a common proper clock.

## 2b · A difference recoverable from a second record

The unperturbed unit time tangent on each cut satisfies
$ds(n)=0$ and $dB(n)=P(n)$. Let $R_+,R_-$ be the squared rates
relative to vacuum on opposite drives. The common multiplicative
cost of a slot cancels, even when it depends on the magnitude of
the drive. For $s=\sqrt3/2$ and $z=4/(3\pi)$ put

$$
u=\frac{R_+-R_-}{R_++R_-}=2Q_+-1,\qquad
v=\frac{u}{zs+\sqrt{(zs)^2-4u^2}} .
$$

This inverts $Q_+=1/2+zsv/(1+4v^2)$ for $|v|<1/2$.
The cancellation requires equal service under reversal. It holds
for both [replays](README.md) by independence of the retries.

Now add H's earlier [central pilot counts](../matter/EQUAL.md).
For the uncentred equilibrium comparison at **pilot zero**, write
$\Delta_n$ for the active fraction under positive drive minus that
under negative drive. On this sharp preparation the calibrated
identity is $\Delta_n=E P(n)^2/3$. These are distinct from the
centrally subtracted clock answers at receiver zero, which have
zero difference. Thus

$$
[dv(n)]^2=\frac{E^2 B^2 P(n)^2}{196}
          =-\frac37 v\Delta_n .
$$

The discrepancy between the two predicted squared clock rates
on the same tangent is consequently

$$
D_n=(-g_m(n,n))-(-g_F(n,n))
=\frac{-6v\Delta_n}{7Q_+(1-Q_+)}
  \left[zs\frac{1-4v^2}{(1+4v^2)^2}\right]^2.
$$

The [reader](tangents.py) uses the two common-gain charge readings
and the [original paired journal](../matter/equal.json). It receives
no polarization, drive magnitude or normal components in the rate
formula. The labels select which cuts contain the event. The sharp
source, chart registration and limiting mask calibration are inputs
to the implication. The [checks](test_elapsed.py) compare it with
direct differentiation on each cut, then replace the distinct
journals by a single copy as a failure control.

| Time tangent | Predicted difference in parts per trillion |
|---|---:|
| Rest | 6.09 ± 0.96 |
| Positive X | 17.60 ± 2.31 |
| Negative X | 3.90 ± 0.71 |
| Positive Z | 9.51 ± 1.37 |
| Negative Z | 9.51 ± 1.37 |
| Positive X and Z | 16.15 ± 2.14 |

For each paired pilot trial the signed difference is in $[-1,1]$.
With $N=2^{46}$ the radius $\sqrt{64/N}$ adds at most
$12\exp(-32)$ to the [charge error budget](README.md). Interval
arithmetic carries both uncertainties. Positive X and the oblique
tangent remain tied at this resolution. The Z pair has equal exact
predictions. The table resolves differences **between the forecasts**.
The common-gain charge measurements have errors of order 41000
parts per trillion. They cannot directly resolve any of these gaps.

If a frame-independent clock on just the reduced records read the
full ruler on all six paths, identical input laws would have to
give different rates. The positive and negative X predictions
already contradict that assignment. The mark ruler predicts one
rate across the directions, but timing all serial retries still
changes its value. A physical comparison requires independently
matched paths and calibrated instruments with access to whatever
extra records actually influence their rates.
