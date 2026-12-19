# What two endpoint clocks can establish

**2a · Local timing and 2b · Shared comparisons.** On each of the
two fresh guarded histories, chronology alone excludes both proposed
constant relative rates $170/171$ and $172/171$. Equal rates fit
all eight histories. Even allowing the rate and offset to vary
between histories, **no history admits one exact duration for
every outward and return leg**. The test includes retries and
each route's processing time.

[Protocol and replay](README.md) · [Calibration plan](GUARD_PLAN.md)
· [First six histories](results.json) · [Guarded histories](guard.json)
· [Exact calculation](calibrate.py) · [Witnesses](calibration.json)
· [Independent timing programs](test_calibrate.py)

## The recorded events and the clock hypothesis

At seal, homes 0, 6 and 79 agree on the active records for each
settled L1 preparation. A is home 0 and B is home 6. A can decode
its reply locally. This additional comparison uses both endpoints'
journals. For exchange $i$, retain four labels.

| Label | Endpoint event |
|---|---|
| $a_i$ | A first launches the request |
| $r_i$ | B receives it from 9 or 20 |
| $s_i$ | B first sends the reply toward 7 |
| $u_i$ | A receives the reply from 4 |

Count one reference write of $\pi/(6\log 3)$ at A as one unit.
Allow B's write to span $p>0$ units with arbitrary offset $h$.
Hold both parameters fixed over a single history. A contact on A's
write $n$ can occur anywhere in $[n-1,n]$, and on B's write $n$
anywhere in $[h+p(n-1),h+pn]$. No duration is assigned to slot
order. This is a closed-interval relaxation using the four endpoint
events only. The first send at B follows its receipt by at least
one label, and the next launch at A follows the previous receipt
by at least one label. Thus distinct leg choices respect local
chronology even at the interval boundaries. The model allows
simultaneous events at a shared boundary and zero-duration legs.

B's interval between receipt and first send is outside both legs.
Time spent returning to either sender and retrying lies inside
the corresponding leg. The calculation keeps all 672 completed
exchanges, including failed local guesses.

## Results in A writes

The first six histories have 48 exchanges each. The two guarded
histories have 192 each. The rate interval is exact. $L_*$ is the
largest common minimum duration that the labels can accommodate.
$\epsilon_1$ is the least uniform error of a single reciprocal
duration at $p=1$. The last two columns give one optimizing rate
and its error when the rate is free.

| L1 seed | Setting | Feasible $p$ | $L_*$ | $\epsilon_1$ | Fit rate | Least error |
|---|---|---|---:|---:|---:|---:|
| 1771001 | Ordinary + | [250/251, 1261/1258] | 3 | 251/2 | 1261/1258 | 311537/2516 |
| 1771002 | Ordinary − | [4751/4764, 483/482] | 7/2 | 92 | 1636/1639 | 296851/3278 |
| 1771003 | Prompt + | [1324/1333, 379/378] | 2 | 115 | 1324/1333 | 297549/2666 |
| 1771004 | Prompt − | [2137/2151, 1611/1603] | 4 | 63 | 1474/1479 | 185129/2958 |
| 1771005 | Directed + | [695/701, 637/633] | 2 | 29 | 1 | 29 |
| 1771006 | Directed − | [662/669, 679/673] | 3 | 5/2 | 1 | 5/2 |
| 1781001 | Guarded + | [3109/3119, 455/454] | 5/2 | 3/2 | 844/845 | 2359/1690 |
| 1781002 | Guarded − | [3217/3227, 1565/1562] | 5/2 | 3/2 | 1 | 3/2 |

The signs identify the launched deviations. Both ordinary histories
exclude both benchmark rates. Both prompt histories retain $170/171$
and exclude $172/171$. Both original directed histories retain both.
The benchmarks come from a [different four-station comparison](../signal_clock/TETRA.md).
No equality of rates across these preparations or with those stations
is assumed or established. These are deterministic compatibility
intervals under the clock hypothesis.

## Exact bounds

Let the outward and return durations lie in $h+[x_i^-,x_i^+]$
and $-h+[y_i^-,y_i^+]$, respectively. Subtracting the two encounter
intervals gives

$$
\begin{aligned}
x_i^- &= p(r_i-1)-a_i, & x_i^+ &= pr_i-a_i+1,\\
y_i^- &= u_i-1-ps_i, & y_i^+ &= u_i-p(s_i-1).
\end{aligned}
$$

Put $F=\min_i x_i^+$ and $G=\min_i y_i^+$. Requiring every leg to
have duration at least $L\ge0$ is equivalent to
$L-F\le h\le G-L$. Eliminating $h$ gives the complete set of tests

$$
2L\le u_j-a_i+1+p(r_i-s_j+1)\qquad\text{for every }i,j.
$$

At $L=0$ the intersection of these half-lines gives the rate interval.
At any feasible rate, $M=(F+G)/2$ is the largest allowed floor,
attained at $h=(G-F)/2$. Maximizing $M$ gives $L_*$, attained at
$p=1$ in all eight cases.

Next require every nonnegative leg duration to fall within
$D\pm\epsilon$ for a single $D\ge0$. In either direction the
greatest lower endpoint can exceed the least upper endpoint
by at most $2\epsilon$. Within each direction the offset
cancels. Therefore

$$
2\epsilon \ge W(p)
=\max\left(0,\ \max_i x_i^- - F,\ \max_i y_i^- - G\right).
$$

This is sharp. At the offset above both directions have least upper
endpoint $M\ge0$. Every lower endpoint is at most $M+W$. Every leg
can therefore take a duration in $[M,M+W]$. Choose $D=M+W/2$ and
$\epsilon=W/2$. The best error follows by minimizing $W$ over the
feasible rates. Both $-2M$ and $W$ are maxima of affine functions.
The [reader](calibrate.py) uses rational arithmetic at interval
endpoints and changes of active line. The [tests](test_calibrate.py)
check the supporting lines against the recorded cycles and independently
optimize the four individual encounter times per cycle with linear
programming.

### Witness on 1781001

Use the zero-based indices in [the guarded records](guard.json).
Cycles 191 and 0 give $0\le -3109+3119p$. Cycles 28 and 191 give
$0\le2730-2724p$. These attain the two endpoints of the rate interval.
Outward durations from cycles 0 and 55 compared with the upper
endpoint of cycle 44 give

$$
 2\epsilon\ge\max(671-669p,\ 176p-173).
$$

The lines intersect at $844/845$. At that rate $h=-74/845$ and
$D=5927/1690$ permit all 384 legs with $\epsilon=2359/1690$,
so the lower bound is attained.

## Why the range remains open

Every smaller nonnegative floor down to zero is feasible. In a
model with a common flight time and unknown nonnegative extra
latency on each leg, any such floor can be assigned to flight.
The labels therefore give **no positive lower bound on range**.
The apparatus uses eight outward hops and three returning hops.
Variable routing times, retries and unequal processing can all
contribute to the spread. The comparison leaves variable clock
rates and different calibrations for other preparations open.

The [paired-clock delay lemma](../paired_clock/Delay.lean) (`calibration`) illustrates
how an independent upper bound on nonflight time could change that
conclusion. The [clocks and echoes proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(`prop:cap-echo`) requires a calibrated light return with turnaround
removed in a static, spherically symmetric class of geometries.
These transported deviations supply no
such light calibration. A [single-clock surface test](../six_stations/README.md)
would additionally require repeatable relays with bounded itinerary
dependence. No spatial dimension or gravitational delay follows here.
