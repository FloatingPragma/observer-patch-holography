# How much flight time do later reports allow?

**2b · Later signals bound the first flight even if every wait
can change.** In Unison Loom observers 0 and 319 can check
five further crossings between homes 152 and 215 after a
round trip spanning 14 labels. If the two legs of that trip
are direct light journeys between fixed comoving homes, its
flight time F in a flat expanding chart of constant rate g
must satisfy

\[
             gF < \log(7/5).
\]

The trial \(g=0.05,\ F=14\) fails. The inequality needs no
oscillator calibration. The identification of the endpoints
and their communication with physical journeys is a hypothesis.
This comparison gives an upper limit. It leaves arbitrarily
short flights possible. Loom is a candidate. The final law is open.

[Matched clock experiment](GAP_CLOCK.md) · [Reader](future_legs.py)
· [Independent counts](test_future_legs.py) · [Flight bound](FutureLegs.lean)

## 1 · What is in the delivered records?

Use the [four level 2 settlements](manifest.json), LF SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`. Start
with the 371 disjoint triples of [matched hand intervals](GAP_TEST.md).
Use the **reset** at each of the three events. The next
sign of the hand may be read elsewhere. No sign value is used.
The [interval list](gap_clock.json) ends at label 24. Follow
the authenticated [active parents](JOURNAL_RANGE.md) to settlement,
without predicting a hand or field after that window.

For each selected triple take sender A at label s, relay B at
\(s+d\) and A again at \(s+2d\). Each commitment includes a
local sign and depends on the preceding commitment in this
sequence. Here d is the first ancestry lag. In L2-6093 one
sequence with all its subsequent alternating readings is

| Home | Local labels in the chain |
|---|---|
| 152 | 1, 15, 69, 116 |
| 215 | 8, 46, 98, 123 |

After 15 the chain has five more legs. For each leg choose
the earliest sign at the other home whose commitment includes
the previous one. Every version imports its own predecessor
and the three neighbours' preceding versions. The first
possible import at the other home therefore has lag d in
both directions. Once included, a commitment stays included.
Taking the earliest qualifying sign preserves every available
continuation. A second calculation propagates the longest
alternating subsequence through every parent set, keeping the
maximum length at each commitment. It recovers the same counts
for all 371 triples. Silent intermediate versions may carry
the references.

## 2a · Which readings enter the limit?

K counts further legs. The table gives the strongest bound
on a trial conversion \(F=2df\) within each settlement,
using sign events for all endpoints. Each row uses its own
home pair. Times s and d are local labels and label differences.
The last column rounds the upper limit up.

| Booking | A | B | s | d | K | Later labels starting at B | Upper limit on gf |
|---|---:|---:|---:|---:|---:|---|---:|
| 6093 | 152 | 215 | 1 | 7 | 5 | 46, 69, 98, 116, 123 | 0.024034 |
| 7093 | 313 | 25 | 3 | 6 | 5 | 21, 29, 54, 60, 84 | 0.028040 |
| 8093 | 178 | 125 | 2 | 9 | 3 | 33, 42, 65 | 0.028380 |
| 9093 | 291 | 203 | 1 | 8 | 2 | 31, 43 | 0.043322 |

For 71 triples there is no further qualifying leg. Retain
these as unconstrained. If even silent commitments count as
physical endpoints, the pair 27 and 25 on L2-6093 has
162 further legs after label 3, giving \(gf<0.006136\).
The counts below include every starting triple. They can
share later commitments. They are counts of incompatible
assignments, with no sampling or independence assumption.

| Trial g | Sign endpoints, f = 1 | f = 1/2 | f = 1/4 | All endpoints, f = 1 | f = 1/2 | f = 1/4 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0 | 0 | 0 | 94 | 0 | 0 |
| 0.03 | 8 | 0 | 0 | 334 | 180 | 94 |
| 0.05 | 50 | 2 | 0 | 371 | 282 | 120 |
| 0.10 | 167 | 50 | 2 | 371 | 371 | 282 |

These comparisons use the [same trial assignments](GAP_CLOCK.md).
There f gives the flight duration per label of the first trip
in units of the calibrated source period. No subsequent gap
needs that conversion here. Shortening F at fixed g can remove
a contradiction. The observations constrain the product gF.

## 2b · Why waiting does not remove this limit

Use the [flat expanding slicing](ECHO_BUDGET.md) over the
selected chain. Its remaining conformal coordinate is a
positive multiple of \(e^{-g\tau}\), with \(\tau\) comoving
proper time and \(g>0\). The scale and zero are immaterial.
The two comoving positions have fixed separation \(r>0\).
A direct null leg consumes r of this coordinate. Each later
causal crossing consumes at least r. All waits consume
nonnegative amounts.

Let u and v be the remaining coordinates at the ends of the
first two light legs. Thus \(u\ge v+r\). The sum F of their
durations excludes the waits. The two flight factors give

\[
 e^{gF}=\left(1+\frac r u\right)\left(1+\frac r v\right)
 \le \left(1+\frac r {v+r}\right)\left(1+\frac r v\right)
 =1+\frac{2r}v .
\]

After K further legs the remaining coordinate is positive.
Hence \(v>Kr\), giving \(K(e^{gF}-1)<2\).
[Lean](FutureLegs.lean) checks the product bound, each
backward step and the final inequality. The limit for this
isolated chain is sharp. Set r to one, \(v=K+\epsilon\)
and \(u=v+1\), with no waits and direct future crossings.
The last event has coordinate \(\epsilon>0\). Taking it
arbitrarily small approaches the limit.

No failure to import a record is used to infer spacelike
separation. The positive references must represent causal
communication at the stated locations. Changing comoving
positions, a detour included in the first flight duration,
or a distributed reader changes the test. Its physical use
requires an independent lower bound on travel or on the
expansion accumulated in flight.

~~~sh
python -B -m model.candidate_laws.unison_loom.future_legs
python -B -m pytest -q model/candidate_laws/unison_loom/test_future_legs.py
~~~
