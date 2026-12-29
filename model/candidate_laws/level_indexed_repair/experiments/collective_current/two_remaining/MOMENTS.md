# Can the neighbours resolve a crowded group?

**Yes, on a regular group of seven stations.** Give the
reader just the first and last paid sides at each of the
seven, and a set of sums from their neighbours. It recovers
every shortfall. In the search for pairs, two shortfalls
split at 123598, met again at 123597 and split once more.
[Changing the route](REUNION.md) explained the response at
the meeting.

These are results of [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](MOMENTS_PLAN.md) ·
[Detector](moments.py) · [Follow-up](moment_paths.py) ·
[Native acquisition](moments_run.py) · [Books](moments.json.gz)

## 2a · What the detector sees

Open with stock four. At an even station the first three issues
leave one unit. Each later intake funds the very next departure
and never exceeds three units. At the end of an intake, including
an empty one, the difference $d$ between cumulative issues and
receipts is thus the shortfall from three available payments.
It lies between zero and three. The books have distinct entries
for incoming and outgoing payments.

Take an even centre, the six even stations two contacts away
and the twelve odd neighbours of those seven. Require the
regular contact pattern, with all nineteen distinct and
working. Place the centre at zero. Write $z=a+b\omega$ with
$\omega^2+\omega+1=0$. Even steps use the three cube roots of
unity, odd steps their negatives. The reader checks orientation
and rejects a fold. These are addresses in a contact chart.
They supply no physical distance.

For each odd neighbour v report the number of receipts from
the seven minus the number of issues to them, $B_v$. Report
the first and last paid sides at all nineteen. At the nine
rim payers also report the number of complete turns made on
all their contacts. The comparison supplies aligned prefixes.
It withholds all seven even counts. The outside readings
contain information about those counts.

Use each of the weights $f=1,z,z^2$. Form

$$
\sum_e d_e f(e)=
\sum_{e\to v} (f(e)-f(v))+
\sum_v B_v f(v)+
\sum_{v\to e} (f(v)-f(e)).
$$

Here e ranges over the seven. The two arrow sums count
individual issues on their contacts. The identity follows by
cancelling the two contributions at v on each ticket.
At a station with all three directions in the sum, a complete
turn contributes zero. Both the steps and their squares sum
to zero. For the rim neighbours use their reported number
of turns. The first and last paid sides give the remainder
at every station.

The resulting five integers give total count, sum S of
locations and sum Q of their squares, including repetitions.
For two shortfalls the product is $(S^2-Q)/2$. The two
roots are unique as an unordered pair. In particular
$2Q-S^2=0$ means they coincide. The comparison with S alone
counts ties among possible arrangements. The law need not
realize every alternative.

## A sixth integer resolves the triples too

This additional calculation followed the planned test.
Three at the centre and one at each of three alternating
ring sites all give $S=Q=0$. On Level 2, seed 86104, cut 92,
the group at 82 has this ambiguity. The actual three are
at 94, 80 and 152.

Add $h=ab(a-b)/2$. It is integral and equals the coefficient
of $\omega$ in $z^3$ divided by six. A turn changes the sum
of cubes relative to three copies of the central value by
$3$ or $-3$, real in either case. Thus the same cancellation
works for h. At the centre h vanishes. It alternates between
one and minus one on the ring.

Write $N=\sum d$, $H=\sum dh$. At a ring address w compute

$$
N+\frac{2\operatorname{Re}(\bar w S)}{3}
 +\frac{2\operatorname{Re}(\bar w^2 Q)}{9}+h(w)H
 = 6d_w + d_0 .
$$

Indeed $|w|^2=3$. For another ring site at relative angle
$\theta$, its coefficient is
$1+2\cos\theta+2\cos(2\theta)+\cos(3\theta)$.
This equals six for the same site and zero for the other
five by the finite geometric sum. Division by six therefore
returns the ring reading as quotient and the central reading
as remainder. This works over the whole allowed range.
Six at the centre would instead tie one at every ring site.
The regression enumerates all $4^7=16{,}384$ bounded patterns.
The first five integers give 11,470 distinct reports. The
sixth separates them all. This is a calculation of capacity.

## 2b · Following both gaps

| Reading | Whole Level 2 | Level 202 regions |
| --- | ---: | ---: |
| Groups per cut | 246 | 264 |
| Comparisons | 33,948 | 36,432 |
| At most two, all recovered | 33,266 | 32,963 |
| More than two | 682 | 3,469 |
| Exactly three / ambiguous with five integers | 564 / 1 | 1,792 / 15 |
| Pairs / ambiguous with total and S | 1,190 / 336 | 2,675 / 919 |
| Pairs at one station | 232 | 461 |
| Distinct starts there | 156 | 358 |

The sixth integer recovered all 70,380 groups, including the
crowded ones. Groups and prefixes overlap. None of these
counts estimates a probability from independent samples.

Keep one start per opening, cut and station. With k missing
payments the sender skips its previous last side, then the
preceding sides up to k. Read the last side before each
departure. Check the actual issues and receipts on both ends.
Continue only when the receiving stations have no earlier
reserve and exactly the predicted contacts are missing.
Stop also at a sender or target next to a collector, a missing
address or the end of the record.

| Consecutive clean transfers of the pair | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 2 | 112 | 19 | 21 | 0 | 3 | 1 | 0 |
| Level 202 | 236 | 62 | 48 | 6 | 4 | 2 | 0 |

All 768 testable departures agreed with the latest readings.
Using only the launch directions and updating them solely for
these two gaps missed 27. Shifting the launch door by one
missed all 491 testable first departures. The stopping reasons
were another gap (211), adjacency to a collector (204), spare
reserve (73), the end of the sample (25) and a missing address
(1). The one reunion was on seed 86103 from cut 76. Treating
the two as independent first choices would skip the same door
twice. The station skipped two different doors.

## 1 · How much of the route must remain visible?

For each nonempty clean path develop the chart of all its
senders. Check also whether any of them skipped an unrelated
payment between launch and finish. Nine paths fail this last
test, including the reunion. For the other 157 let W count the
senders whose last paid side changed. Write D for the sum of
the two endpoint coordinates relative to the launch.

Every step adds its displacement to D. At a fixed sender
successive skipped directions run backwards around the
three doors. Full payments leave their order unchanged.
Each triple of missed directions contributes zero. A remainder
of one or two contributes one unit step or its negative.
The two last-side readings give the remainder. Thus for
$D=a+b\omega$,

$$
\max(|a|,|b|,|a-b|)\le W .
$$

This is the triangle inequality for that norm. Equality held
101 times. Every eligible path left at least one changed door
away from the endpoints. On 76 paths a changed door also lay
away from the launch and both endpoints. The next issue at
311 changed stations went to the predicted neighbour and
disagreed with the old direction. Nine further readings were
beyond the retained prefix.

Consequently two gaps cannot travel together arbitrarily far
in such a chart while leaving only a bounded number of changed
doors under these conditions. A growing trail, compensating
traffic or a different collective observable remains possible.
The result establishes neither binding nor a species, proper
time or rest energy.

## Replay

Run `python -IBS moment_paths.py` with Python 3.11 or later
here. With NumPy and a C compiler run `python -IB moments_run.py`.
The uncompressed archive has SHA-256
`20a209ee97cb45b533711331ae2739a1020bbe832580e183fe6a07b990648351`.

Use placement one, ascending priority, seeds 86101 through
86106 and separate settlements with reversed independent
work. Both traversals on each whole Level 2 sphere agreed.
At Level 202 the settlements at radii 118 and 120 about home
61797 agreed on both lanes through 100 half-services within
17 contacts. The [locality check](joint_sphere.py) covers the
required neighbourhood since $17+100<118$. Matching openings
on Levels 9 through 202 have these same local prefixes.
This test cannot select one of those levels. It leaves larger
regions, different openings and later histories open. The
windows are bounded settlements. No whole Level 202 run is
claimed. The 23 even comparison cuts from 56 through 100 are
laboratory selections. No duration is assigned to them.
