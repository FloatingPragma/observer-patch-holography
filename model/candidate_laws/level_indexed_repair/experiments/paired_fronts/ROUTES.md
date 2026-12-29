# Which equally early route reaches a detector?

**All five receivers are eight payments away. The centre wins
six times as many openings as either outer receiver.** This is
a way to measure a transverse displacement that the first arrival
date misses. In level-indexed repair v0.1 a single released unit
can make this comparison. The final law, the interpretation of
the result as a time and the identification of a particle remain
open.

## 1 · Calibrate the detector positions, then change the preparation

Use the [beacon books](MOVING.md) to identify the two rows of
detectors at x = 4 and −4. The reader matches a paid contact in
each direction between working neighbours. Leave the contacts
and priorities in place. Now give every working station one unit
and the source one extra. Use no signal label. A single surplus
forces a single next payment until collection. Match the issues
and receipts in order, even when the surplus comes back to a
station it has visited. The step count is from those agreements.
It makes no use of elapsed simulator time.

The first instrument uses independent, equally frequent initial
doors. This is a choice of preparation. A shortest path of m
payments fixes the hands of m different payers. All other
initial hands are free. The first path is therefore shared by a
fraction 3^(−m) of openings. Distinct paths from the same start
of the same length fix conflicting choices at their first fork.
Their fractions add. The [reader](routes.py) searches the entire
working graph for every shortest path. It checks a [native
settlement](routes_acquire.py) in each class, with all untouched
hands at seed 1843. This is a finite count with one check per
class. The measured fractions rely on the specified distribution.

## 2a · Direct reading and control

| Domain | Source O | Five positive-side receivers in order | Five negative-side receivers in order |
| --- | ---: | --- | --- |
| Complete Level 3 | 2302 | 2526, 2498, 2246, 1860, 1886 | 1502, 1492, 1518, 1450, 1470 |
| Bounded Level 202 | 1338 | 2426, 2422, 2420, 2418, 2414 | 570, 574, 576, 588, 748 |

Both sides on both panels give 1, 4, 6, 4, 1 arrivals per 6,561
openings at payment eight. All five first dates are the same in
the funded calibration. In the single-surplus runs we ask which
receiver the payment actually reaches. On separate openings,
choosing a first door outside every shortest path gives zero
early hits. Over all twelve such controls including the longer
flights, the outlets later record 36 receipts on Level 3 and
77 on bounded Level 202. Counting until clearance would ask a
different question.

[Original plan](ROUTES_PLAN.md) · [Level 3 paired tickets](routes-3.json.gz)
· [Bounded Level 202 paired tickets](routes-202.json.gz)

## 2b · Predict a longer flight

Start at the middle station on the opposite row. For example
1518 pays toward the row containing 2246. The middle five terms
of the square of the four-step polynomial are 28, 56, 70, 56, 28.
Those are the measured arrival counts in units of 1/3^16 at
payment sixteen, in both directions on both panels. Each flight
continues without a reset. The tests cover 1,016 shortest paths
across the two lengths, two directions and two panels.

There is a [second control](SHELL_PLAN.md) that needs no target
to set the hands. Give all stations at distance j from O the
same hand. Try all 6,561 choices of the hands at distances zero
through seven. This correlates different stations in one shell.
A shortest path visits each shell just once, so its early hit
probability is unchanged. The [independent openings](shells_acquire.py)
reproduce all five counts on both sides of both panels. When
we use only the three settings constant across shells, all ten
receivers miss on each panel. The marginal frequencies on a single
shell are unchanged. Independence across shells matters.

[Level 3 enumeration](shells-3.json.gz) · [Bounded Level 202 enumeration](shells-202.json.gz)

## 2b · Do the routes also carry information in ordinary traffic?

The [ordinary source at 158](../particle_identification/propagation/ordinary_front/README.md)
gives an independent check on the bounded Level 202 chart. Keep
the four-unit opening, five original sources, placement 1 and
seed 1477. We examined these books after the paid-route study.
Here a bit can spread along many paths at once. There is no
single-surplus selection or new distribution of hands.

At each station mark the first receipt carrying the bit through
the entry just before its next issue. Follow shortest paths out
from 158. Count a path if at every step the next station receives
the marked payment in that window. Except at the source, require
the sender to have completed its own window before or at the issue.
Match both ends by ordinal and payload and verify the source-off
control. Count each station sequence once, even if a link repeats
the bit. The [reader](ordinary.py) uses no service dates.

At distance 2n a regular ring has six rows of n+1 outlets with
shared corners. Count each corner once. The expected multiset
therefore has six copies of C(n,k) for k from zero to n−1. Every
entry agrees at distances 2, 4, 6, 8, 10 and 12. The totals are
6, 18, 42, 90, 186 and 378 marked paths to 126 distinct receivers.

The same run tests a possible conversion into delay. Stations 238
and 212 first learn the mark on entry 23 and receipt 11. Both
have the same compact bytes through that entry. Their pilots 233
and 215 each paid four times beforehand. Yet six paths qualify
at 238 and four at 212. Stations 1614 and 1662 also learn on
entry 23 and receipt 11. They have identical incoming slot and
payload sequences through that receipt. Their pilots 1611 and
1657 each paid three times, while six paths qualify at 1614 and
one at 1662. The outgoing doors differ in this second comparison.
Physical addresses distinguish the stations in both cases.
These clock readings alone cannot recover the relative path
counts, even at the same contact distance.

At distance fourteen there are 41 receivers in place of 42.
The working contacts give 755 shortest paths, of which 754
carry the mark in the required windows. Station 888 gets the
mark from 895 at entry 40 and issues at entry 43. The first
marked payment from 867 reaches it at entry 47. Six paths
through 895 qualify and the seventh through 867 arrives too
late. These counts distinguish routes available in the contact
chart from routes in the actual comparison. They give no estimate
of independently sampled hits in this ordinary opening.

## What would a much longer row measure?

On a regular extension of this front, moving one step sideways
along the next row is a binary choice. For n steps in the x
direction every shortest route makes n such choices. The two
contacts between successive even stations are fixed by their
positions. Exactly k sideways choices reach the kth outlet,
giving C(n,k) paths. This argument assumes the same regular
contacts and no shortcuts. Only n = 4 and the five central
outlets at n = 8 were checked on the actual panels.

On the positive side write s = 2n and u = n−2k as in the paired
comparison. Reflect the axes on the negative side. For even
n put m = |u|/2. Define I as the natural logarithm of the ratio
of central to observed hit probabilities. The common factor
3^(−2n) cancels. The measured noncentral ratios at n = 8 are
5/4 and 5/2. In general

    I = log[C(n,n/2)/C(n,k)]
      = 2 Σ atanh((2j−1)/(n+1)),    j = 1,...,m.

Integrating 1/(1−t²) from zero to z shows that atanh z lies
between z and z/(1−z²). Thus for m positive

    u² / (2(n+1)) ≤ I ≤ u² / (2(n+1)) / (1−((2m−1)/(n+1))²).

At the centre I is zero. When n grows with u of order √n, the
difference between I and u²/s tends to zero. On two independent
arms the corresponding average approaches (u²+v²)/(2s) in the
same sense. This is the transverse dependence in the
[paired-report proposition](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).
It follows here from comparing hit probabilities. The fronts
themselves had a [flat side](VOLUME.md).

For a fixed nonzero slope r = |u|/n below one, the same sum
divided by n is a midpoint sum for the integral of atanh from
zero to r. Its limit is

    ((1+r) log(1+r) + (1−r) log(1−r))/2.

This exceeds r²/2 since atanh z exceeds z for positive z.
Thus the quadratic relation holds under transverse scaling by
the square root of the distance. It fails as a common rule at
fixed angles. A diffusion model already has the measured
binomial law.

**The remaining comparison is operational.** Every counted hit
still takes 2n payments. I measures relative rarity.
The absolute probability for the entire forward row is only
(2/9)^n. A physical implementation would need an independently
recorded delay, phase or work cost that tracks the logarithmic
ratio on the same preparation. The detector above establishes
none of these conversions. In particular these counts cannot
supply the incident and returned energies for the
[one-link mass test](../particle_identification/joint/pair_line/return_scan/MASSES.md).

Run `python3 -IBS routes.py` and `python3 -IBS ordinary.py` for
the recorded evidence.
With NumPy and a C11 compiler run `python3 -IB routes_acquire.py`
and `python3 -IB shells_acquire.py`. Both check the reversed
traversal before comparing the uncompressed records.
