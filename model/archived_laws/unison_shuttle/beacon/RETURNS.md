# A charge leaves home 0 and comes back

**A double recorded at home 0 on close 3155 reaches 572 and
returns to 0 at 3419.** The same sign can be followed through
every comparison. Electric readings along the path distinguish
it from its time reversal. The elapsed return interval is
264 writes on home 0's own reference clock. This is the only
one of five recorded returns to pass the reversal test.

[Selection](RETURN_PLAN.md) · [Both directions](returns.py)
· [All legs and returns](returns.json) · [Detector plan](ROUND_PLAN.md)
· [Readings](round.json) · [At 0](round.py) · [At 1279](audit_round.py)
· [Clock bounds](RANGES.md)

## 1 · A return requires one identity

Use every active close in the five complete ordinary neutral
Shuttle L3 settlements, with the [original five stations](../transit/CARRIERS.md)
0, 654, 572, 1204 and 1019. Two short legs on 818010
suggested this follow-up. Earlier comparisons used parts of
the same surveys. This is a retrospective study.

Follow each nonzero sign through the order of actual contacts.
Each exchange with a single moves the sign. At a meeting
between two nonzero signs end both identities, even for two
equal signs. Link consecutive observations at the stations
only if the recorded words preserve the same identity.
Keep repeated visits to the same station when checking continuity.
A return needs two consecutive changes of station, A to B
and then B to A. A different sign of the same charge fails
that test. For an origin A the elapsed interval runs from its
last observation before reaching B to its first on return.

The forward search at 0 and a backward search at 1279 agree
on the station predecessors, all 35 legs and all five returns.
The clocks below count active reference writes of $\pi/(6\log 3)$
at each reporting home. B's column gives the first and last
intermediate station close. The sign can wander in between.

| Start | Legs | A | B | Sign | A's closes | B's closes | Elapsed at A |
|---|---:|---:|---:|---|---|---|---:|
| 717002 | 6 | 1204 | 572 | Vacancy | 1679–1894 | 1814–1817 | 215 |
| 818010 | 2 | 1204 | 572 | Vacancy | 33–121 | 80–81 | 88 |
| 919006 | 2 | — | — | No return | — | — | — |
| 1020040 | 9 | 0 | 572 | Double | 3155–3419 | 3366 | 264 |
| 1130007 | 16 | 1204 | 572 | Vacancy | 2114–2245 | 2175–2197 | 131 |
| 1130007 | same 16 | 572 | 1204 | Vacancy | 3514–3576 | 3534 | 62 |

On each sphere every ordered station pair with a return
has just one such interval. The last two have different origins.
The 215 and 88 belong to different settlements. There is no
repeated return time series here for measuring expansion.

## 2a · Which readings follow the sign?

On [1020040](../propagation/before_l3/receipts.json), home 0
has the full survey at seal 4176 and 1279 at seal 4172.
The order of the contacts identifies the same double at
265 closes across 110 distinct homes. Its first few addresses
are 0, 64, 2, 76. Around the turn it visits 537, 572, 575.
It returns from 195. Only the endpoint elapsed time needs
just the one local reference. Verification of the identity
and the route uses the other reports delivered to 0.

For every return use the [paired detector comparison](PAIR.md)
on the entire interval, including both endpoints. Align
reporters' reference labels for the field comparison. The
electric measurement for each close uses the two opening
offers on the following write. A time average at each home
controls fixed offsets. As a further check, subtract the
signed measurement on the time-reversed path from that
on the recorded path. Combine every use of an edge before
taking the squared weights. The sign and recorded occupations
give a unit-response prediction for both comparisons.

The circulation weights use the independent imaginary loop
readings. Quiet rings require no transfer during that write
at any supporting home. Restrict them also to the rings
touching a home visited on this journey for the last column.
Each entry below is the contrast against zero in detector
standard errors.

| Start and origin | Path | Against reversal | All quiet rings | Quiet on route |
|---|---:|---:|---:|---:|
| 717002, 1204 | 4.25 | 3.01 | 23.35 | 5.48 |
| 818010, 1204 | 3.64 | 2.77 | 18.48 | 5.51 |
| 1020040, 0 | 4.90 | 4.42 | 29.14 | 11.61 |
| 1130007, 1204 | 1.94 | 1.96 | 19.18 | 5.54 |
| 1130007, 572 | 0.92 | −0.17 | 12.51 | 3.28 |

Use the [conditional Gaussian errors](../cycles/METHOD.md).
The cutoff is 3.58792 for 30 two-sided tests at 1% total
error, counting checks against the unit predictions.
Including the 60 earlier station and path tests gives
3.86496. At both cutoffs, every unit prediction is compatible
with the measurement, with absolute disagreement below
1.90 detector errors. Only the journey from 0 resolves all
four columns. On this trip the reversal contrast is
304.04 with standard error 68.76 and prediction 262.
It supports the specified direction in aggregate. It cannot
locate the carrier at each individual close from the electric
measurements alone.

The second calculation rebuilds the visits from the destination
backwards, handles the covariance of adjacent homes and takes
differences of measured openings around each ring. All 20
integer weight digests, path predictions and counts agree.
Continuous scores agree within $10^{-9}$ in absolute value.

## 2b · Which geometric and gravitational conclusions follow?

The [stationary range test](RANGES.md) gives a sharp upper
bound of 132 writes for 0 to 572 without demanding an equal
division of time. Treating the returning double as a reflected
light signal would supply exactly the missing speed premise.
Longer trips can reflect slower motion or a longer route.

On the same return, [the two orthogonal contrasts](Pair.lean)
give a lower bound on the total squared opening signal after
fixed offsets. At the wider cutoff the path term exceeds 3.22
and the quiet circulation on the route exceeds 179.85.
The conditional area-weighted focusing ratio therefore exceeds
122.04 using the unrounded scores. This uses the path and
one circulation only. The reversal uses the same path data.
Do not add its bound.

The [flux, energy and optical premises](BALANCE.md#2b--what-the-measured-premise-gives)
are still needed for that implication. The circulation can
involve other sources. The timing and field readings establish
a finite transported sign with a return. They leave its mass,
species, long-term stability, radial distance and the cause
of any gravitational delay open.
