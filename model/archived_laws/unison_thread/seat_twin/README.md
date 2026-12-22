# How far could a returning hand have travelled?

**One free turn per write cannot be the exact proper duration of a moving
hand that leaves and rejoins an inertial home in flat spacetime.**
On these actual returns it would use up all the elapsed home time.
Even the *sign* of the time difference between two routes stays open
when the rate is inferred from the clean detector signs instead.

[Plan](PLAN.md) · [Follow-up](FOLLOWUP.md) · [Measurements](results.json)
· [Reader](read.py) · [Finite bounds in Lean](Twin.lean)

## 1 · Same charge before release

Use receiver 0's verified deliveries from the [two ordinary settlements](../seat_clock/REPLAY.md)
and the [matched reversal](../seat_reunion/README.md). Both legal orders
on the ordinary spheres were checked upstream. Receiver 1279 agrees on
the active comparisons at seal. This is retrospective analysis of the
same runs. No simulator positions, embedding, assumed light cones,
unrecorded comparisons or global time enter the route reader.

Keep the [clean cohort](../seat_clock/README.md) with live transfers
on at least two distinct writes before cancellation and no like-load
encounter. Start at each recorded release detector and undo the route,
reading the reciprocal endpoint's words. Require the charge at every
preceding close, the transfer labels and the entire route to match the
forward reconstruction. Count consecutive visits to one address, with
a close elsewhere in between, excluding opening and cancellation.
Nested excursions can overlap. These counts are not independent trials.

| Ordinary L3 | Prefix | Clean paths | Paths with returns | Returns | All moving | Longest live return | Release |
|---|---:|---:|---:|---:|---:|---|---|
| 1963001 | 65 | 48 | 18 | 41 | 32 | Vacancy 188, home 594, closes 7–24 | 594 on 25, minus |
| 1973001 | 63 | 48 | 12 | 23 | 17 | Vacancy 1194, home 541, closes 12–22 | 541 on 23, minus |

These are finite signed paths ending in cancellation. They establish
neither persistence beyond release nor a stable massive species.

## 2a · Which part of the route can 541 detect?

In the verified paired preparation the last appointment at 543 on 21
exchanges the offers on edge 1796. Both vacancies from 1194 left 541
after 12. Both arrive from 543 at 22. In the ordinary arm the vacancy
closed 21 at 540 and transferred back through 543 on 22. In the other
arm it stayed at 543. Both cancel with 538 on 23.

| Arm | Moving + waiting writes | 541's peers on 22 in order | Its words | Predicted plus on 23 at unit rates | Recorded |
|---|---:|---|---|---:|---|
| 00 | 8 + 2 | 533, 543, 538 | 40, 28, 10 | 0.21137 | minus |
| 10 | 7 + 3 | 543, 533, 538 | 28, 10, 10 | 0.06569 | minus |

The transfer word 28 is second or first. Through 21 the local words
and peers agree. The two sets of pulse reports on 541's incident edges
first differ on 23. All its detector signs through 63 agree. The slot
distinguishes these paired records. It supplies no fractional duration
and a blind exchange of two independent identical draws cannot send
a chosen message.

Let $s,r$ give the free hand duration for a moving or waiting write.
Count any number of live transfers in one write once. The proposed
elapsed difference $\tau_{10}-\tau_{00}=r-s$ changes sign between
$(0.95,1)$ and $(1,0.95)$. The ordinary clean log likelihood ratios
(unit divided by alternative) are **−0.151 and −0.235** on 1973001,
**1.906 and 0.731** on 1963001. Neither direction is excluded at the
existing threshold $\log 400$. These are predictions on changing
the interpretation of the hand rate with other gates held fixed.
Arm 10 supplies no additional independent trials.

## 2b · A timing test without an optical reconstruction

Assume an inertial home, a common event with the hand at each
endpoint and elapsed time $D$ on that home's calibrated reference.
Use one active interval $\pi/(6\ln 3)$ as the unit and $c=1$. Test
whether the transported hand measures proper time $\tau=ms+nr$
across $m$ moving and $n$ waiting writes. For an intermediate event
a distance $R$ from home, write $u+v=D$ for the home-frame times
and $a+b=\tau$ for the carried durations. In flat kinematics each
leg obeys $u^2\ge a^2+R^2$ and $v^2\ge b^2+R^2$. The triangle
inequality on $(a,R)$ and $(b,R)$ gives

$$
4R^2 + \tau^2 \le D^2.
$$

This holds even with accelerations and in any spatial dimension.
At unit turns $\tau=D$ on every live return, forcing $R=0$.
Changing addresses supplies no positive lower bound on $R$.

### What the signs leave open

Project the ordinary [conditional likelihood comparison](../seat_clock/README.md#what-the-numerical-bounds-mean)
onto $(ms+nr)^2$ for each selected return. Keep the original padding,
subdivision and rate domain $[0,2]^2$. Remove all radar constraints.
The intervals below enclose the *minimum allowed duration* and the
corresponding *largest upper bound* on distance. Neither column
estimates a physical distance. Direct matrix propagation checks the
polynomial forecasts at the nominal rates, witnesses and five percent
controls. The search uses the inherited numerical allowances and
conditional independent sign model. It is separate from the exact Lean proof.

| Home | Counts | Rate restriction | Minimum duration | Largest radius bound |
|---|---|---|---:|---:|
| 594 | 16 + 1 | $r=1$ | 1.2070–1.2090 | 8.4784–8.4786 |
| 594 | 16 + 1 | Both free | 1.0585–1.0612 | 8.4834–8.4836 |
| 594 | 16 + 1 | Both at most one | 1.2031–1.2087 | 8.4784–8.4787 |
| 541 | 8 + 2 | $r=1$ | 7.5644–7.5665 | 3.2691–3.2703 |
| 541 | 8 + 2 | Both free | 7.5092–7.5115 | 3.3006–3.3020 |
| 541 | 8 + 2 | Both at most one | 7.5639–7.5667 | 3.2690–3.2706 |

The unrestricted witnesses use $r>1$. If **all** visited homes are
inertial comparators, the all-moving returns to 594 on 3–7 and to
1195 on 1–3 force $s\le1$. Consecutive live waits at 592 on 13–14
and 530 on 17–18 force $r\le1$. The last restriction tests these
necessary conditions. For each witness the file gives an intermediate
close with a positive possible radius on two straight legs for that
single return. No simultaneous embedding of all visits is claimed.

### How much clock variation would a positive distance require?

For a supplied zero-shift description take finite pieces with elapsed
lapse budgets $e_i$, carried durations $a_i$ and lengths travelled
relative to the reference observers $l_i$. Require
$e_i^2\ge a_i^2+l_i^2$ on every piece. [SeatTwin.total](Twin.lean)
gives $E^2\ge\tau^2+L^2$ for their sums. Thus even a time-dependent
spatial scale cannot support $L>0$ if the lapse is everywhere one
in home time and $\tau=D$. At that exact hand calibration a lower
bound on travel would require $E/D\ge\sqrt{1+(L/D)^2}$. This finite
implication assumes the stated segment inequalities. An independently
calibrated range would have to bound $L$ in that same description.

The [proper-time theorem](../../../../Lean/Time/ProperTimeCalibration.lean)
assumes an affine calibrated history. The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
also requires matched optical comparisons and a modular calibration
for its expanding branch. Neither follows from the release sign.
A positive length, the physical interpretation of the turn and a
gravitational response to a measured source all remain open.

## Recheck

From the repository root in the [Thread environment](../REPLAY.md),
use the linked settlement replays above for the original receipts.
For the pinned extracts run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=model/candidate_laws/unison_thread/seat_twin
python -m model.candidate_laws.unison_thread.seat_twin.read
python -m pytest -q -W error "$d"
(cd Lean && lake env lean "../$d/Twin.lean")
~~~
