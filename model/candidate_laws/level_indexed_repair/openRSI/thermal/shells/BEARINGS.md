# One pulse train can exclude the eight-clock calibration

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** On the 312 purchase send two identified light pulses from 8 to 3 along the same oblique path. Divide the arrival interval by the launch interval to obtain $R$. Compare the absolute sines of the arrival and launch angles from the local radial lines, obtaining $S/s$. Form

```math
Z=\frac{S/s}{R^3}.
```

If the [eight-clock calibration](SCAN.md#one-power-of-the-count-for-eight-observers) holds across the eleven purchases, that one train must give

```math
\boxed{\frac{7}{32}<Z<\frac{409}{864}\qquad\text{or}\qquad Z>\frac{193}{128}.}
```

Even with the radial order and every station gain unknown, **a reading near one fails**. The gap extends from about 0.4734 through 1.5078. Both alternatives are sharp when no coasting probe, radius or extra timing comparison is required.

[Signed books](fronts.json.gz) · [Purchase protocol](FRONTS.md) · [Exact replay](bearings.py)

## Who measures what?

On the first lap use command, route and shift zero. Buy $X=104j$ at 3 and the remaining $1040-X$ at 10, for $j=0,\ldots,10$. Compare within one priority and repeat at the other. At **each** purchase, 8 issues directly to 19, 21 and 3, with $N_{19}$ matched payments to each. Here $N_i$ counts all receipts at i on the exposure. At 312 each of those three links carries 132 payments. The [reader](bearings.py) checks both sides of those links and the links from 23 to 40 and between 21 and 38.

Assume each complete duration is $c_i\sqrt{N_i}$ with fixed positive station gains, over one common stationary interval per purchase. The [rank test](SCAN.md#one-power-of-the-count-for-eight-observers) forces this exponent if all eight clocks use the same positive power. Use the same spherical vacuum description, with fixed areal radii, common $\lambda$, mass $M\ge0$ allowed to change by purchase and $F_i^2=1-2M/r_i-\lambda r_i^2\gt 0$. No choice of which end is inside is needed.

For the additional test require a repeatable free light path and stationary clocks compared in the same proper-time units. Measure both bearings in the local stationary frames, with $s\gt 0$. The pulses have equal propagation time in the stationary comparison. Hence $R=F_j/F_i$ for a train from i to j. The [conserved angular momentum per unit energy](../../../experiments/tidal_shape/ONE_RAY.md) gives $S/s=(r_i/r_j)R$. These are extra physical comparisons. The [direct exchange timing test](EXCHANGES.md) excludes steady delays for all the retained payments on the 21 and 38 link when clocks use only their signed payment pasts at those events. The signed books identify the payments but contain no such angles or elapsed readings. A variable wait can invalidate the use of spacing as a rate measurement.

## One measured train and three predictions

Write $A_X=Z(8\to3)$ and $B_X=Z(8\to21)$ on purchase X. The readings must obey

```math
\begin{aligned} A_{312}-1&=\frac52(B_{312}-1), & A_{728}&=\frac{36}{23} A_{312},\\ A_{728}-1&=\frac{77}{23}(B_{728}-1), & B_{728}&=\frac{90}{77} B_{312}. \end{aligned}
```

Use the 8 to 21 train at 312 first. For each of the other three trains, measure the interval ratio and reserve the bearings. The predicted sine ratio is the predicted Z times the measured $R^3$. For the first train itself the allowed values are

```math
\frac{11}{16}<B_{312}<\frac{341}{432}\qquad\text{or}\qquad B_{312}>\frac{77}{64}.
```

**Proportional books.** For trains from 8 to 19 and from 23 to 40, at every purchase $Z=1$. Thus $S/s=R^3$. This does not require $R=1$. It also gives the launch constraint $s\le R^{-3}$ if $R\gt 1$.

## Why the readings are linked

Set $f_i=r_i-\lambda r_i^3$, $m=2M$ and $C_i=1/(r_i c_i^2)$. With common exposure parameter D,

```math
N_i=D^2 C_i(f_i-m),\qquad Z(i\to j)=\frac{f_i-m}{f_j-m}.
```

Use the last quotient algebraically even for pairs without a measured train. The [count table](SCAN.md#one-power-of-the-count-for-eight-observers) gives $N_i=a_iN_{19}+b_iN_{40}$. In particular $N_8=3N_{19}$, $N_{23}=3N_{40}$ and

```math
24N_{21}=27 N_{19}+9 N_{40},\qquad
24N_3=21 N_{19}+55 N_{40}.
```

The varying $N_{19}/N_{40}$ requires at least two masses. Comparing the constant and linear coefficients in m therefore gives

```math
C_i=a_i C_{19}+b_i C_{40},\qquad
C_i f_i=a_i C_{19}f_{19}+b_i C_{40}f_{40}.
```

This proves $f_8=f_{19}$ and $f_{23}=f_{40}$, hence the proportional-book prediction. Put $H_X=(f_{19}-m)/(f_{40}-m)$. The same identities give

```math
H_X=\frac{C_{40}N_{19}}{C_{19}N_{40}},\qquad
N_i Z(8\to i)=a_i N_{19}+b_i N_{40} H_X.
```

At 312 the counts $(N_{19},N_{40},N_{21},N_3)$ are $(132,180,216,528)$. At 728 they are $(180,132,252,460)$. In particular

```math
A_{312}=\frac7{32}+\frac{25}{32}H_{312},\qquad
B_{312}=\frac{11}{16}+\frac5{16}H_{312}.
```

At any purchase the ratio of the two departures from one is $55N_{21}/(9N_3)$. Across purchases $Z(8\to i)$ varies as $N_{19}/N_i$. This gives the three predictions.

The measured endpoint counts are $96+12j$ and $216-12j$. Thus $H_X$ increases strictly, with $H_0=(20/33)H_{312}$ and $H_{1040}=(135/44)H_{312}$. Yet $H_X-1$ has the fixed sign of $f_{19}-f_{40}$, necessarily nonzero. It follows that

```math
0<H_{312}<44/135\qquad\text{or}\qquad H_{312}>33/20.
```

Substitution proves both gaps.

## The direct link from 21 to 38

At 312, 21 pays 38 directly 72 times. At 728 it does so 84 times. For a repeatable light train in this direction let $P_X=Z(21\to38)$. Put $t=C_{40}/C_{19}=(15/11)H_{312}$. The 21 and 38 counts at 312 are 216 and 252, exchanged at 728. Their coefficients in the count table are interchanged too. Hence

```math
P_{312}=\frac67\frac{1+3t}{3+t},\qquad P_{728}=\frac{49}{36}P_{312}.
```

The first expression increases with t. Since $0\lt t\lt 4/9$ or $t\gt 9/4$, the train at 312 must satisfy

```math
\boxed{2/7<P_{312}<18/31\qquad\text{or}\qquad 62/49<P_{312}<18/7.}
```

The [interval and bearing ratios](SCAN.md#one-power-of-the-count-for-eight-observers) must each change by the factor $7/6$ from 728 to 312. The gap additionally tests their absolute values together on one setting.

## Why the gaps cannot be widened

Choose any allowed $H_{312}$ and set $C_{19}=1$, $C_{40}=H_{312}(180/132)$. This fixes every $H_X$ by the counts. Use $\lambda=0$, $r_{40}=1$ and $r_{19}=H_I$, taking $I=1040$ on the lower branch and $I=0$ on the upper. Set

```math
m_X=\frac{r_{19}-H_X r_{40}}{1-H_X}.
```

On the lower branch $H_X\le H_I\lt 1$. On the upper $H_X\ge H_I\gt 1$. In both cases $0\le m_X\lt \min(r_{19},r_{40})$. Use the two coefficient identities to set every $C_i$ and $r_i=f_i$, then $c_i^2=1/(r_i C_i)$. The new radii lie between the ends. Taking $D^2=N_{19}/(r_{19}-m_X)$ reproduces all eight count rows with these same gains. For example setting the endpoint radii to 1 and 2 gives $A_{312}=299/864$ with 19 inside, or $179/64$ with 40 inside.

The 3 and 21 radii are strictly between the ends, while $r_8=r_{19}$. The 38 radius is also strictly between the ends and differs from the 21 radius because their coefficient ratios differ. Small nonzero angular separations allow free oblique trains between each of these tested pairs of distinct shells on all eleven settings. For impact parameter b near zero the azimuth swept along a monotone radial leg is

```math
\int_{r_{\min}}^{r_{\max}}\frac{b\,dr}{r^2\sqrt{1-b^2F^2/r^2}} .
```

This increases continuously from zero with positive derivative. A sufficiently small common angular separation works across the finite list by choosing the launch angle for each setting.

**A control with unequal radii on proportional books.** Allow the static band to extend past the two ends. Take $\lambda=1/7$ and $(r_{19},r_{40},r_8)=(1,3/2,2)$. Then $f_8=f_{19}=6/7\lt f_{40}=57/56$. Use the lower-branch construction with $H_{1040}=f_{19}/f_{40}$ and replace the radii in the mass formula by the f values. The remaining f values are realized on the increasing branch between 1 and $3/2$. The whole band through 2 stays static by concavity of f and $m_X\lt 6/7$. On the 8 to 19 link, $R^2=2$ and $(S/s)^2=8$. A rule equating the two ratios would fail even though $Z=1$.

Run `python3 -IBS bearings.py` for the count checks, rational bounds and controls. Sharpness concerns whole durations and the stated light tests alone.
