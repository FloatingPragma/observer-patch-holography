# Can a freely wandering pulse serve as a ruler?

**The mean return count measures connectivity.** Observer 0 can
time a return via each of 19 other homes. On the [Duet bearings](../../README.md#how-two-bearings-give-depth),
no round ball gives those mean counts by constant speed along shortest
paths with a common waiting allowance. This holds for both choices
of clock below. It excludes that use of the pulse. A diffusing pulse
in either geometry remains possible.

This calculation concerns [Duet](../../SPEC.md) and its
[Duet Shared control](README.md) at Level 0. The final law remains
open. The rim placement of a single home is an assumption to test.
A pair's reconstructed midpoint is a different observable.

## 1 · What is released

Use the [single half](ECHO.md) with an upper hand at each home and
no delay controller. The first payer $A$ is 0 or 13. Take all other
homes in turn as destination $B$ of interest on the same release.
Allow ordinary payments until every home has received the half and
it has come back to $A$. Continue if necessary until all of the first
48 payments have a subsequent receipt by their respective payers.
This supplies a complete window for every reading. Every home is
reachable in at most five transfers with positive probability.
The waiting times for payments have finite means, so this stop has
finite mean too.

## 2a · What the sender reads

Start on the first payment by $A$. For each $B$, stop on the first
receipt at $A$ following a receipt at $B$. The same return can answer
several questions. Match these events from local payment stamps by
[publication](echo.py) after the run. The sender does not learn during
the trip when the half reaches $B$.

Count all ready face answers at $A$. For a second reading, pause
during each interval when $A$ holds the half again. Both use only
$A$'s face marks between matched events. As a separate check, ask
how often each destination receives the half before the sender gets
it back for the first time. Repeat this check from each of the first
48 departures with its own sender.

### Two ways to predict the readings

Every payment goes to a uniform neighbour. Let $h_j$ be the expected
number of transfers to reach a given home from contact distance $j$.
The [training graph](ranging.py) gives sets of 3, 6, 6, 3 and 1 other
homes at distances 1 to 5 from every centre. Counting the three
neighbours at each distance gives

$$
\begin{aligned}
3h_1&=3+2h_2, & 2h_2&=3+h_1+h_3,\\
2h_3&=3+h_2+h_4, & 3h_4&=3+2h_3+h_5,\\
h_5&=1+h_4.
\end{aligned}
$$

The solution is $(19,27,32,34,35)$. Each excursion from $A$ through
its next receipt has mean length $1+h_1=20$. Let $p_j$ be its chance
of including $B$. The expected number of transfers to $B$ and back
is $2h_j$. It also equals $20+(1-p_j)2h_j$ by restarting at an
unsuccessful return. Thus $p_j=10/h_j$.

Each excursion has 19 intervening visits on average. Each visit
contributes mean $f=12.5/q$ face marks at $A$ by the [clock
calculation](ECHO.md). The paused mean $T_j$ obeys the same restart
equation with 20 replaced by $19f$. The continuous mean $C_j$ also
counts one home wait of mean $zf$ for each unsuccessful excursion,
where $z=\exp(-1/32)$ accounts for the higher price at $A$. Hence

$$T_j=19f/p_j,\qquad C_j=T_j+zf(1/p_j-1).$$

A second calculation uses the matrix $L$ of degree minus adjacency.
Define $R_{AB}$ as the difference between $A$ and $B$ when one unit
enters at $A$ and leaves at $B$ through unit conductances, so
$R_{AB}=(e_A-e_B)^\mathsf TL^+(e_A-e_B)$. This is a graph
calculation. No electric coupling is assumed. The vector of mean
steps to $B$ solves $Lh^B=3\mathbf1-60e_B$ by the first step rule
and zero column sums. Subtract the equation for $A$ and take the
difference at $A$ and $B$. This gives $2h_j=60R_{AB}$. Thus the
predictions from contacts alone are

$$p_j=1/(3R_{AB}),\qquad T_j=57 f R_{AB}.$$

[Tests](test_ranging.py) solve the stopped reward and visit equations
directly at every ordered pair, including the first departure with
no clock charge.

## 2b · A distance test independent of clock units

Assign unit bearings from the first three nonconstant contact modes
as in [Duet](../../geometry/ball.py). Suppose the endpoints lie
on the unit rim. Let $s=\sin(\theta/2)$ for their opening angle.
In a ball of constant curvature $K\le1$ with radial metric
$dr^2/(1-Kr^2)$ and angular metric $r^2d\Omega^2$, the shortest
distance between those rim points is

$$
d_K(s)=
\begin{cases}
2\arcsin(\sqrt K s)/\sqrt K & K>0,\\
2s & K=0,\\
2\operatorname{arsinh}(\sqrt{-K}s)/\sqrt{-K} & K<0 .
\end{cases}
$$

This follows by bisecting the isosceles triangle at the centre.
The sine rule on the right triangle gives the generalized sine
of half the distance as $1\cdot\sin(\theta/2)$.

The clock means satisfy $2T_2=T_1+T_5$ and $2C_2=C_1+C_5$ exactly.
But $s_2^2=1/3<s_1s_5=\sqrt{(3-\sqrt5)/6}$ from the bearings.
The distance increases strictly with $\log s$ and is strictly convex
in it. Its second derivative is $2s/(1-Ks^2)^{3/2}$ in the interior,
with the endpoint inequality following by continuity. Therefore

$$2d_K(s_2)<d_K(s_1)+d_K(s_5).$$

No common offset and positive multiplier turn those distances into
either set of clock means. This restriction applies to these
bearings, endpoints, clocks and preparation. It leaves other
signals, position dependent delays and the two curvature assignments
themselves open. The comparison does not locate a centre on an
observer's path or establish a shared proper time.

## What the releases show

The 96 Duet and 32 Duet Shared releases alternate between origins
0 and 13 within each rule. We average destinations at each contact
distance within a release. The errors below are one standard error
across releases. Each release contributes one reading per distance.

| Contacts | Prediction paused | Duet | Duet Shared | Prediction continuous | Duet | Duet Shared |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 477 | 468 ± 36 | 453 ± 56 | 488 | 481 ± 36 | 468 ± 56 |
| 2 | 678 | 649 ± 34 | 632 ± 55 | 699 | 672 ± 34 | 661 ± 54 |
| 3 | 803 | 751 ± 33 | 774 ± 49 | 831 | 780 ± 33 | 811 ± 51 |
| 4 | 853 | 807 ± 34 | 828 ± 58 | 884 | 837 ± 35 | 868 ± 59 |
| 5 | 878 | 723 ± 43 | 863 ± 87 | 910 | 750 ± 44 | 901 ± 91 |

| Contacts | Visit before first return | Duet | Duet Shared |
| --- | ---: | ---: | ---: |
| 1 | .526 | .521 ± .004 | .511 ± .008 |
| 2 | .370 | .369 ± .006 | .356 ± .011 |
| 3 | .313 | .317 ± .008 | .300 ± .014 |
| 4 | .294 | .301 ± .008 | .281 ± .017 |
| 5 | .286 | .289 ± .009 | .270 ± .019 |

To compare shapes, fix the line through the measured paused means
at 1 and 5 for each proposed distance. Subtract its prediction
from the reading at each of 2, 3 and 4 and average those errors
equally. Form the same contrast within each release to keep all
correlations when finding its uncertainty. The endpoints supply
the calibration. The prediction column below uses the finite
contact law to calculate the expected error of each line.

| Distance | Predicted error | Duet | Duet Shared |
| --- | ---: | ---: | ---: |
| Contact resistance | 0 | 77 ± 30 | −15 ± 52 |
| Round, $K=1-4.5(1-\sqrt5/3)^2$ | 60 | 115 ± 28 | 45 ± 42 |
| Round, $K=1$ | 114 | 149 ± 27 | 101 ± 35 |

The Duet returns through the opposite home are unexpectedly short.
The low far endpoint affects **every** fitted line, including the
contact prediction. Keep the three errors together. The clock
counts and the exact law of this endpoint have a
[separate check](OPPOSITE.md).

## Replay

After [training](ECHO.md#replay), use a fresh directory. The first
command writes the predictions before drawing proposals. The
independent replay checks the first eligible stop from the sequence
of receipts.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.ranging ranges native/direct.json
python -m model.candidate_laws.duet.experiments.duet_shared.range_test ranges verify
python -m model.candidate_laws.duet.experiments.duet_shared.range_test ranges score
~~~

The 4,409,382 comparisons use seeds 261010000 through 261010095 for
Duet and 261010096 through 261010127 for Duet Shared. The manifest
has SHA-256
`a73bc13b4f5cb84886b582eec364787ced4aaf5ce594a21afd3d4e9868c9dd0a`.
The predictions have SHA-256
`2d3941d2f48322951212df9a4aaa73ebf25b1a5d16260568056bf83679fe9b2d`.
