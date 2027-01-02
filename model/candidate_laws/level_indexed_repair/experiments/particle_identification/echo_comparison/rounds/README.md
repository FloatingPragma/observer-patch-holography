# Two visits to the same relays take different amounts of time

**2b · Level-indexed repair v0.1 · Complete Level 4 at stock four.**
At the intake closing on receipt 1,398, observer 200 has
heard that 151 reached **1,078**. Seven other reports would allow at
most **1,077** if each directed journey always took the same time.
In this example even the actual routes match. If every directed link
keeps its own flight time, some relay waits longer on one visit.

These are comparisons of the observers' payment books. Each observer
can use its own clock. To test a proposed translation into comparable
durations, allow any strictly increasing dates for the events in each
book. Only the candidate account has to add the translated intervals.
No agreement on an origin, on a rate per receipt or on simultaneity
enters the test.

On a separate bounded Level 202 preparation, [observer 215](forks/README.md)
can compare predictions from two proposed clocks using the same two
receiving doors. The test still needs an independent duration reading.

## Which reading did we reserve?

[Before opening seed 20270131](PLAN.md) we fixed how to pick seven
reports and mask the eighth. Use three observers A, B, C. A mark is
the author's receipt count. Record the first intake whose closing
maximum reaches the stated mark exactly. The intake is a run of
receipts between issues. The numbers below are **receipt credits at
close**, including when a mark first arrived earlier in that intake.

| Report | From | At issue | Reader | At close | Paid steps in ordinary order |
|---|---:|---:|---:|---:|---:|
| P1 | 200 | 1379 | 151 | 1070 | 3 |
| P2 | 151 | 1069 | 200 | 1387 | 3 |
| P3 | 200 | 1386 | 32 | 1834 | 8 |
| P4 | 32 | 1832 | 200 | 1399 | 8 |
| Q1 | 200 | 1381 | 32 | 1823 | 8 |
| Q2 | 32 | 1823 | 200 | 1394 | 8 |
| Q3 | 200 | 1394 | 151 | **1078** | 3 |
| Q4, revealed | 151 | **1078** | 200 | **1398** | 3 |

For each report measure from the original paid issue, after the
author's intake, to the first receipt delivering that mark. Exclude
the author's wait before issuing. Let $P,Q$ sum four durations each.
The reports are separate transmissions. P2, for example, leaves before
P1 arrives. P2 cannot be a reply to P1.

* Each next P issue precedes the preceding arrival. The sum $P$
  exceeds the interval from the first issue to the last arrival.
* Each next Q issue follows the preceding arrival. The sum $Q$ is
  shorter than that interval for Q.
* A launches P1 before Q1. If A receives B's Q3 closing credit or
  any higher mark in an earlier intake than P4, Q finishes earlier.
  Then **$P>Q$**. The sums use the same four directed pairs, so fixed
  durations would give equality.

Thus the first seven reports forbid 1078 before P4 closes at 1399
under that hypothesis. The actual Q4 violates the ceiling. Using the
first qualifying close handles skipped marks. The test masks the
later B reports at A separately for each choice. It uses completed
records elsewhere. It is a conditional prediction, with overlapping
tests, rather than a forecast made at launch. In a control on these
endpoints alone the seven reports admit fixed durations 5, 7, 3, 7
on AB, BA, AC, CA if Q4 arrives after P4.

## How much can be waiting?

The difference $P-Q$ is the sum of eight positive intervals measured
locally and translated by the proposed account. At A take the gap
between first issues and the gap between final arrivals. Add the
three P overlaps and the three Q waits at the intermediate endpoints.
Each difference uses two events on **one book**. Offsets cancel.

On ordinary priority the paths between 200 and 151 go through 241 and
144 in that order going out and the reverse coming back. Between 200
and 32 the relays are 207, 204, 217, 194, 199, 192 and 385, again
reversed on return. Both sums contain exactly these four paths,
22 payments and 18 relay waits apiece. This route check was selected
after the scan.

Two of the P overlaps enclose local echoes.

* At 151 the issue at 1069 goes to 144. It arrives on 1164. After
  that receipt 144 pays back at 1164, reaching 151 on 1070.
* At 32 the issue at 1832 reaches 385 on 1792. The issue back at
  1793 reaches 32 on 1834.

Let $E$ be the sum of those four individual flights. Let $S$ be the
sum of 200's receipt intervals 1380 to 1381 and 1398 to 1399. The
first and last gaps cover $S$. Thus $P-Q>E+S$.

**Repeatable links.** Each directed link can have a different positive
flight duration. If it repeats, the flight totals cancel exactly.
The intermediate waits obey $W_P-W_Q>E+S$. Some relay on the same
directed path therefore waits longer by more than $(E+S)/18$. In
particular the difference in total waiting exceeds four minimum
flights. A constant turnaround for each ordered pair of neighbours
at each relay fails.

**Variable links.** If each flight lies in $[m,M]$, the four flights
in $E$ are P payments. Cancel them before bounding the remaining 18.
Then $W_P-W_Q>22m-18M+S$. Even independent variations of ten percent
around one positive duration force extra waiting. With no repeatability
or spread bound the data constrain the combined time only.

## Does the result depend on receiving priority?

| Hand seed | Eligible tests | No final report | Violations | Distinct sets of eight reports | All eight arrivals alone | Longer sum always uses fewer payments |
|---|---:|---:|---:|---:|---:|---:|
| [Reserved 20270131](20270131.json.gz) | 1,029,207 | 336 | 62 | 50 | 5 | 2 |
| [Exploratory 1477](1477.json.gz) | 1,035,258 | 295 | 50 | 40 | 8 | 1 |

The last two columns count distinct violating sets. The reversed
settlements reproduced every close in all 90 directed columns. The
[closing maximum argument](../../../common_readings/dispatch/REORDER.md#why-the-group-is-fixed)
extends the sign test to any reordering inside intakes. **Which payment
first carried the mark can change.** For instance Q2 above can use up
to ten payments. The identical routes and four-flight bound above
apply to ordinary priority.

For each tied first receipt we also follow all possible suppliers of
that exact mark recursively. We add the largest P counts and smallest
Q counts separately. These are safe outer bounds even if one priority
cannot realize every extreme together.

| A, B, C | Seed | P payments | Q payments | B credit required | Credit shown at A | Q4 close before P4 |
|---|---:|---:|---:|---:|---:|---|
| 8, 194, 25 | 20270131 | 36–38 | 42 | 2370 | 2371 | 3086 before 3087 |
| 25, 32, 781 | 20270131 | 88–90 | 94 | 2710 | 2710 | 3172 before 3174 |
| 50, 151, 7 | 1477 | 62–64 | 76 | 1465 | 1466 | 3001 before 3002 |

For 50, every arrival is alone. The longer total divided by its payment
count exceeds the shorter mean by a factor greater than $76/64=19/16$.
If each payment costs $f$, the extra relay waiting exceeds $12f$ plus
50's intervals 2987 to 2988 and 3001 to 3002. The [earlier five echoes](../relay/README.md)
give a separate bound on the same opening.

## Replay and scope

Run **python3 -IBS read.py** here for the [offline comparison](read.py).
It checks the archived digests, the masked scan, the endpoints,
the control and the matched paths. Run **python3 -IB acquire.py** in
the native model environment with NumPy and a C11 compiler to regenerate
both openings under both priorities, including the supplier bounds.
The [exporter](acquire.py) compares the decompressed archives byte for
byte. Each path step lists sender, credit first learned, credit issued,
receiver and credit received.

The 0 and 7 counters are checked against native records. The other
columns are passive reconstructions from the matching paid issues
and receipts in the shared books. They need no additional message.
An observer with its local book alone need not know them. This test
rules out a particular stationary translation of these records.
[Fixed flights with variable waits](../../../common_readings/dispatch/README.md#what-a-fixed-travel-time-can-still-explain)
remain possible. A physical signal, independent ranging and the
response to a measured source are still needed to infer gravity.

[Comparing all ten clocks at once](CALENDARS.md) bounds two intervals on 0’s book and shows why testing every pair separately can miss an inconsistency.

[Two orders of the same routes](affine/README.md) exclude even fixed
affine transfers for the first reports on five triples of a fresh
opening. [Two separate counters](prompt/README.md) use prompt returns
to predict a shared intake for 241 distinct payments on another opening.
