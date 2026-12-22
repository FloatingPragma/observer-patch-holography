# What observer 8 can predict from one delivery

**The recorded transfers help predict noisy field readings at 8.**
The prediction works with a growing 3D interior. A stationary
surface makes the same predictions, even for the four real-valued
components. The response equation and clock enter as assumptions.

[Plan](SINGLE_PLAN.md) · [Receipts](held.json.gz) · [Tapes](held.npz) ·
[Forecast](single.py) · [All local predictions](single.json) · [Tests](test_single.py)

## 2a · No matched openings and no noise subtraction

Take six fresh ordinary L1 Latch settlements, one at a time. At
vertex 12 on home 8's face hide every loop reading, including
copies, and every close. Give 8 the two opening offers at each
contact and the transfers recovered from the recorded load words
and visits strictly before the predicted write. A separate check
cuts the journals at each prediction, strips all other metadata
apart from the layout and rebuilds the comparison from those
prefixes. All 75 local forecasts reproduce exactly. All six full
digests agree with the ordinary law with no intervention wrapper.

The comparison is retrospective. Home 8 has the remote journals
after delivery. Forecasts use earlier **origin** records. These
records might arrive at 8 after the local measurement. The target
is a conditional distribution for a distinct meter.

Let $t=w-1$ be origin loop time on active write $w$. Use the
[chart's bearings](../refinement/chart.py), $\rho=0.995$ and distance
$D(\theta)=2\arcsin(\rho\sin(\theta/2))$ at the nearer endpoint.
For the opening use $j=0$. A gain on write $j\ge1$ enters the
loop channel at time $j$. Use that input only if

$$
 D(\theta)\le0.630(t-j).
$$

Initialize the included links from the first offers. Insert identity
and zero for excluded opening turns and gains. Use the [independent
Taylor calculation](../refinement/ordinary.py) with the supplied
port operators and the [loop products](../../../unison_loom/reader.py)
to predict the four means. This reuses the finite surface response.
The chart selects which readings can enter. The geometry alone gives
no amplitudes. The same calculation without the mask reproduces
each local mean. It also gives all 42 vertex forecasts together.
Each recorded component has specified independent normal read noise
of variance 3. The noise on this meter never controls a later repair.

For a competing mean $q$ measure the advantage of $m$ in nats,
$\sum_i[(y_i-q_i)^2-(y_i-m_i)^2]/6$. Positive favors $m$.
The controls suppress the entire mean, set all gains to zero at
the same opening, or require one extra period for every input
away from the detector. The last test uses the same instrument
and masks, modified only at positive distance.

| Opening | Active writes | vs zero | vs no currents | vs extra delay |
| --- | ---: | ---: | ---: | ---: |
| 202612919 | 37 | 38.77 | 17.39 | −0.036 |
| 202612920 | 10 | 8.74 | 0.22 | −0.033 |
| 202612921 | 8 | 10.25 | −2.04 | −0.157 |
| 202612922 | 5 | 4.66 | 0.85 | −0.047 |
| 202612923 | 4 | 5.73 | 3.85 | +0.039 |
| 202612924 | 11 | 24.87 | 1.70 | −0.175 |
| **Combined** | **75** | **93.00** | **21.96** | **−0.410** |

At 12, 289 of 300 readings are inside the nominal 95% intervals.
Standardized residuals have mean 0.067 and RMS 0.988. Opening 919
provides most of the advantage over suppressing currents. On 921
the suppressed prediction scores better. The delay alternative
scores slightly better overall. Even if the proposed mean is exact,
its expected advantage over that delay on these inputs is only
0.085 nats. An unpaired local record has little sensitivity to it.

Across 42 instruments, including 12 and counting each report once,
11,980 of 12,600 readings lie inside their nominal intervals.
The advantage over suppressing currents is 1,050.56 nats.
This is a check of conditional predictions on six histories.

## 2b · One possible growing interior

Use a common proper period $T=\pi/(6\ln 3)$ conditionally, light
speed one and the FLRW metric

$$
 ds^2=-d\tau^2+a(\tau)^2(d\chi^2+\sin^2\chi\,d\Omega^2).
$$

Place the shell at $\sin\chi_0=\rho$ on the near hemisphere.
Set $a=T b/6$ with $0.998\le b\le1.002$. For example,
$b=1+0.002\tanh(\tau/T)$ increases, changing its sign of variation
gives contraction, and $b=1$ gives a static chart. The enclosed
volume of this slice is $4\pi a^3\int_0^{\chi_0}\sin^2 x\,dx$.
Home 8 can use its own worldline as origin for directions and times.
The centre of this auxiliary shell is a distinct location. No
radial interior has yet been located relative to 8 by parallax.

Give the loop response local speed $0.105$ in causal units. One
period permits between $0.630/1.002$ and $0.630/0.998$ of comoving
travel. Both extremes give identical integer bins for all 5,040
contact-to-vertex pairs. For [ordered meetings](SCHEDULE.md) allow
the causal speed, at least $6/1.002$ per period. Every one of the
75 actual orders admits such a schedule. The largest required
budget is 4.34010. The clocks resolve neither the meeting times
within a period nor the speed of a circulating hand. The schedule
tests the visits conditional on their lists. It does not generate
the priorities, the gains or the force.

**An exact rival.** Use a stationary sphere of radius $0.995T/6$
in flat spacetime. The slow response stays on its surface, replacing
$D$ by $0.995\theta$. Every mask and hence every predicted mean
is identical. The largest required meeting budget is 4.32403
by interior chords or 4.34026 by surface arcs. Even strictly
surface communication fits. This model drops the direct interior
propagation assumption in [the curvature bound](BOUNDS.md).
The [echo comparison](ECHO.md) would distinguish these specific
paths. The [clock comparison](CLOCKS.md) addresses a separate
freedom that even perfect light timings leave.
