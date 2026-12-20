# A moving clock separates two readings of the same exchange

**The triplet at 3 records the full free turn.** A short flight
at half the assumed light speed fits the original pair measurements
on this opening. The more sensitive analyser rules it out on the
same calibration.

[Plan](CLOCK_PLAN.md) · [First comparison](duration.json) ·
[Forecast](clock_forecast.json) · [Fresh readings](clock_read.json) ·
[Checks](test_duration.py)

## 2b · Room for several contacts in a write

The [response at 11](CONES.md) requires an account of how several
comparisons can change a load before the next write. Here is one
trial clock assignment for just the load comparisons. Put static
homes at the directions recovered from the parent matrix, rescaled
to a nearest chord of $c\gamma/93$. Use $\gamma=\pi/(6\ln 3)$ per
active write with a common time origin supplied for this test.
The speed unit $c$ is stipulated.

Divide the period into 31 equal slots. Allow one to exchange priority
inputs with neighbours. A meeting can start when both preceding local
meetings finish. Allocate one slot for exchanging current loads and
offers at $c$ and moving a hand on a transfer at $c/2$. This takes
$1/93+2/93$ of the period. Even serial service of all 30 contacts
fits. The [reader](duration.py) needs at most 13 meeting stages
on the 140 active writes of the 32 ordinary starts. This allocation
leaves the loop measurement, joint sampling and consent untimed.

## 2a · A clock that travels with the current

On 202612740, home 3 reads a hand from 4 that moved just once.
Take all of its free phase before the port operations, as in
the calibrated predictor. Suppose it measures proper duration.
With speed fraction $v$, one crossing of the stated chord and
otherwise static waiting, the fractional loss would be

$$
d=\frac{1-\sqrt{1-v^2}}{93v}.
$$

At $v=1/2$ this is 0.00288117. Both hands would lose this much.
All twelve original [pair thresholds](score.json) admit it.
Two reject $v=3/4$ at the same separation.

The first analyser is comparatively insensitive. With
$w=|N_{1,x}|^2$ its first marginal is
$1/2-2w(1-w)\cos^2(\pi/16)\sin^2(\pi d/12)$.
Measure instead the phase between the axial and tangent triplet
components. At 3 the partner measurement is later in the sampling
order. The reduced triplet has weight one half. With the recorded
turns and a supplied shift $z$, the plus probability is
$1/4+\sqrt{w(1-w)}\sin(z+\pi d/6)/2$.

| Analyser shift | Full turn | Trial flight | Observed bracket |
| --- | ---: | ---: | ---: |
| Zero | 0.250000 | 0.250337 | 0.24999976 to 0.25000000 |
| Negative | 0.249663 | 0.250000 | 0.24966263 to 0.24966288 |
| Positive | 0.250337 | 0.250675 | 0.25033712 to 0.25033737 |

The displacement magnitude is $\pi(2-\sqrt3)/(6\cdot93)$.
All 66 complete settlements keep the original words, offers and
closes fixed. The three thresholds use 22 controlled bisections
each. These are numerical resolutions of the supplied instrument.
The displaced controls resolve the difference in both directions.

The first upper endpoint happens to be exactly one quarter, a
bisection point. Widen the bracket by a **full additional bin**
$2^{-22}$ and $10^{-9}$ for arithmetic. Inverting the sine on
$0\le d\le1$ gives $d<0.00000205$. In static flat space an
unaccelerated hand using the whole period maximizes proper
duration between the endpoints. Even that permits a chord
of at most $c\gamma\sqrt{2d-d^2}<0.00203\,c\gamma$.
The proposed chord is $0.01075\,c\gamma$.

The exclusion depends on a mobile clock, the phase ordering,
fixed transport calibration and static flat endpoints. The
program gives the hand a free turn per active write irrespective
of motion. Inferring physical time needs an independent duration
or range comparison. A smaller chord remains compatible with
this test alone.
