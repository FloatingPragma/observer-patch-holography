# Which reports does H subtract?

On all 72 [phase and power preparations](PHASE_PAIR.md), H subtracts
the latest known L receipt counts after H's own receipts 6 and 8.
The difference counts receipts at L. The books leave the elapsed time
between H's readings undetermined.

[Replay](upstream.py) the [166 local books per cut](upstream.json.gz)
with `python3 -IBS upstream.py`. Use `python3 -IB upstream.py --native`
to repeat the preparation and compare every book through the H8 cut.
This is the common prefix before the choice of report. The settings,
priorities and tags match [phase_power.py](phase_power.py).

## Follow each report back to L

H sees the delivered count and the last payer. Reconstructing its
route uses the 166 books together and the laboratory contact table.
Match each payment by issuer, neighbour and one-based ordinal on that
directed link. Starting at an H receipt, follow every preceding arrival,
including that receipt, back to its issue. Repeat using only the prefix
before each issue. At L read the number of preceding receipts. Take the
maximum, starting from zero. Missing outside books can only increase
this lower bound. It equals the actual delivered stamp on **576/576**
receipts. Uniqueness below refers to paths inside the retained books.

| Reading | Level 202 path | Level 5 path | Directed ordinals |
|---|---|---|---|
| H6, shortest positive path in `ff-` | 65266 → 65277 → 65252 → 65163 → 65166 → 65165 | 1576 → 1641 → 1616 → 1993 → 1998 → 1995 | 1,1,1,1,2 |
| H8, unique maximizing path | 65266 → 65173 → 65178 → 65183 → 65176 → 65165 | 1576 → 1937 → 2032 → 2039 → 2036 → 1995 | 2,2,3,2,3 |

The H6 and H8 readings are (1,3), (0,3), (0,4) in `ff-`, `-f-`,
`of-` respectively. Zero conveys no positive L mark. H6 comes from W
in all 72 trials. The later report from X
arrives seventh in 36 trials and eighth in 36. H8 can retain a previous
maximum. A subtraction of two such readings cannot simply cancel the
delay of one fixed channel.

## A timing control on the same 73,080 matched transfers

Allow variable local waiting. Identify the two entries of each matched
payment as one vertex and order vertices by every local book. Each
of the 72 resulting graphs is acyclic. For any prescribed positive
flight times bounded by B, take a topological ordering and place
successive vertices more than B apart. Place issues at their vertex and
matched receipts later by their prescribed flight. Leave unmatched
entries at their vertices. This preserves every local order and matched
direction. This construction witnesses consistency of the finite
comparisons. The ordering is auxiliary and has no status as a clock.

The replay uses spacing three. First assign unit flight everywhere.
Then double flight in both directions on the two H links other than
the H6 link, holding issue dates fixed. Every L entry and H6 keep their
dates. H7 and H8 each shift by one in **72/72** trials. This follows
by construction because neither comes from W. Every book,
stamp, phase decision and power decision stays fixed. A constant offset
of H's clock cannot change this interval. The control concerns the
prefix comparisons alone and leaves outside histories and any additional
constraints on response time untested.

An independent comparison would be an already calibrated oscillator at
H, read at receipts 6 and 8 with resolution finer than the difference.
It would distinguish these fits. Counting the same intervening arrivals
again cannot. This leaves the observed phase discrimination intact and
keeps passage time separate from the source count.
