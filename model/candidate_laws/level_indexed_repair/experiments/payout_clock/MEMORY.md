# Bounded memory for one observer's count

**1 and 2a · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
The [paired purchases](TWINS.md) require information beyond the
four signed books if 23 is to keep time with the proposed marked
clock at 40. Here is a local way to carry the required count. Five
bits per tag suffice on the specified network for arbitrary finite
funding after the cut. Three bits worked on the first two panels and failed on the next.
Four worked on all three but fail in an 18-unit purchase.
The final law remains open.

This is a lossless encoding of one comparison, proposed as an
alternative to sending the full count. The native service uses its
original registers. The [reader](memory.py) applies the alternative
to its directed payment records. No extra transmission changes a
payment or selects its date.

## 1 · What is carried

Use the [payment rule](../../SPEC.md) on the eight stations after
the first clearance. At the initial cut all have one reserved unit.
Give one batch of nonnegative integer grants. Use the law's strict alternation of the two
sides. Run without further intervention, drops or overflow. The working contacts form the two
paths below, sharing their first and last contacts. Missing doors
end in collectors.

```text
19 — 8 —  3 — 10 — 23 — 40
     └— 21 — 38 —┘
```

Count receipts of 19 since the cut. In the full description each
station keeps the latest such count it has learned, initially zero.
Each issue conveys the current value and a receiver keeps the maximum.
At 19 advance by one per receipt. Earlier marks clipped at the cut
are zero. A message back from 40 cannot increase 23's knowledge
because 40 learns only from 23.

Keep a residue modulo 32 at each station. Attach it to each issue.
At receipt, let $d$ be the incoming residue minus the local residue,
reduced to $0,\ldots,31$.

* At 19 advance by one. At 23 ignore reports from 40.
* At 40 advance by $d$. It hears only from 23 in issue order.
* Elsewhere advance by $d$ when $1\le d\le15$ and by zero otherwise.

Keep the new residue and emit the advance as the local reading.
Only the comparison register and payload are bounded here. A common start is part of the apparatus. It permits starting
all the residues at zero without knowing the count at 19. The
journal, count reconstructed by summing advances, grants, door
positions and the rest of the repair memory are separate.

## Why five bits suffice

The half-services in this proof specify when a comparison is possible
in the algorithm. They are never used as durations. Number deliveries
from one and let $S_t$ count receipts at 19 through half-service $t$,
zero for $t\le0$. Only 8 pays 19, at most once per half-service.

A station receiving $j$ payments in a half-service issues at least $j$
at its next visit. It has retained its reserve, $j\le3$, and sends
up to three surplus units. Once a station knows count $k$, all later
issues carry at least $k$. Among any three consecutive issues each
door is used once. These observations apply even when a station
already had a large balance.

**At 8.** Starting with receipt $k$ at 19, the three receipts through
$k+2$ guarantee at least three issues carrying $k$ or more by the
visit following receipt $k+2$. One reaches 8. Thus just before step
$t$, station 8 knows at least $S_{t-2}-2$. Negative bounds are vacuous.

**Along a path.** For a station $v$ at distance $e=1,2,3,4$ along
one of the paths from 8 towards 40, just before step $t$ the known
count is at least

```math
S_{t-e}-(3+3^{e-1}).
```

Indeed suppose $S_{t-e}\ge k+3+3^{e-1}$ with $k\ge1$. After 8 paid
for receipt $k+2$ at 19, it made at least $1+3^{e-1}$ further
payments to 19 by $t-e$. They occurred on later visits, after the
guaranteed return to 8. Between those further payments to 19 the
cyclic door gives at least $3^{e-1}$ issues to the chosen next
station. Each carries at least $k$. For every three such arrivals
there is at least one onward issue to the next station by the
next visit after the last of those arrivals. Repeating this
argument through the remaining $e-1$ contacts puts the report at
$v$ by $t-1$. The argument uses cumulative issues since the first
qualifying arrival, including any issues between arrivals.

For $e\le3$ the lag behind $S_t$ is at most
$e+3+3^{e-1}\le15$. At 8 it is at most four. The bounds apply
through a batch of arrivals since processing a receipt cannot
decrease the full count. The sender and receiver on an interior
comparison therefore differ by at most 15 in either direction.
The same applies when 19 sends to 8. The residue rule recovers the
exact positive advance and ignores a stale report.

At 40 the prior value is at least $S_{t-4}-30$. A report arriving
at $t$ cannot carry a count newer than $S_{t-5}$. Even the shortest
route from receipt at 19 to delivery at 40 takes five transfers
on later half-services. The incoming report is never stale, so
the advance lies between 0 and 30. This proves correctness by
induction on deliveries, including for a short run that clears
before a proposed future visit.

## Carrying the raw mark without a common reset

We can improve the bounds using both paths. In the argument for 40
above, take $S_{t-4}\ge k+21$. After the payment for receipt $k+2$,
there are at least 19 more payments to 19 by $t-4$. Between the
first and last of these payments each path receives at least 18
qualifying issues. By $t-2$ at least two reports per path have
reached 23. Their four receipts guarantee at least four issues by
$t-1$, hence a report to 40. This replaces 30 by 21 in the bound on
an advance.

On the contacts between 23 and either 10 or 38, both ends know at
most $S_{t-3}$ through step $t$ by the shortest path from 19. Both
know at least $S_{t-3}-12$ before the step. On the other interior
contacts the earlier bounds already give at most eight difference.
Thus twelve covers all interior comparisons.

Start each residue instead at its own mark modulo 32. The opening
values for 19's count are 121 at 19, 119 at 40 and 120 elsewhere.
Relative to 121, clipping the full values at zero commutes with
taking maxima and reproduces the reset version. Before clipping,
each interior mark can fall at most one below its clipped value.
An interior difference has magnitude at most 13. At 40 the incoming
mark still cannot be stale and an advance is at most 23. The same
five bits therefore deliver the **raw** advances too. This version
uses the existing marks at the cut. It needs no instruction to
erase them simultaneously.

## 2a · Readout and controls

Run `python -IBS memory.py` here. On the [long purchases](README.md)
and [paired purchases](TWINS.md), then the [single grants](SOURCE_PLAN.md),
it matches issues to receipts by
ordinal on each directed contact. It compares every advance with a
separate full-count calculation and checks the latter against the
native clipped marks at 40. Any topological ordering of the directed
payments and local books suffices. The small reader receives only
the two addresses and residues. The full values never enter its
update.

The same rule with modulus eight reproduces every advance on all
34 initial trials across the two priorities. Modulus four fails somewhere
in **each** trial. This tests that decoder, without a lower bound
on other encodings. A different attempted shortcut samples only
the clipped count modulo four at launches at 23. Taking the least
nonnegative difference works throughout the six larger twin
purchases at both priorities. On each $m=30$ control it reads two
instead of six at launch 145. The [check](twins.py) retains both
failures.

A reader at 23 can now reconstruct the count at each payment to 40.
The only incoming contact to 40 is from 23, and no new receipt at
23 interrupts a payout. The two clipped counts therefore agree at
matched completions and receipts. Those are the inputs to the [marked dates](README.md) with the
supplied reference. This comparison need not retain marks from
before the cut. Resetting loses the raw opening numbers. The encoding predicts the information
available for a clock. It does not choose the price of an advance,
supply a physical oscillator or measure proper time.

## Which payments break the three-bit reader?

Give all 1463 units to one station at first clearance, once for each
worker at each priority. The [predictions](SOURCE_PLAN.md) held.
Funding 8 or 19 alone defeats the three-bit reader in each priority.
The other six choices pass. This adds 16 [native trials](single.json.gz)
to the first 34. Modulus 16 passes all 50. Modulus four fails in
every trial. These numbers count entire purchases with at least one
mismatch anywhere in the service.

There are two distinct limitations.

* **Previous count and incoming residue.** When 19 gets the whole grant,
  40 has clipped count 32 after receipt five and reads 40 at receipt six.
  When 21 and 38 get 5140 each, 40 has count 32 after receipt 34 and
  reads 32 at receipt 35. The peer and previous count are identical.
  Both arriving residues modulo eight are zero. No decoder using just
  those inputs can be exact. The receipt ordinal would distinguish
  this pair.
* **Reading an increment from a single symbol.** At 40 the observed
  advances across the three panels are 0, 1, 2, 3, 4, 5, 6, 8, 9,
  10 and 12. An instrument that maps just one symbol to the exact
  advance needs at least eleven symbols, even if the sender may
  change its encoding. Within this class, using the residue difference
  as the symbol, four bits are necessary and sufficient on the tested
  panels. This bound allows neither an extra history nor a trial label
  at decoding. The five-bit result above has a wider domain.

Run `python -IB acquire.py --single` with the native service to repeat
the panel under both traversals. The SHA-256 of the decompressed
archive is
`14879f9344fdf38cf41229c580b5cce5cd3ac6acbd947eacef7a64b868d7b745`.
The [reader](memory.py) checks the predictions, the two independent
counts and the full signed books against the payment recurrence.

## An 18-unit counterexample to four bits

The [short purchases](short.json.gz) test two cases suggested by
an independent search. Both priorities give the following readings
with the reset rule.

* Give 8 nine units. At posting three, 38 hears five from 21 while
  holding zero. Modulus eight treats this as stale.
* Give 8 fourteen units and 10 four units. At posting nine, 23
  hears eight from 10 while holding zero. Modulus sixteen rejects
  a difference of exactly eight. The last payment to 40 already
  went out at posting eight. This failure is local to the comparison
  at 23 and does not change a reading at 40 in this trial.

This rules out four bits for the stated update if every advance
must be exact. A different choice of accepted differences on each
contact remains open. Run `python -IB acquire.py --short` to replay
the native service. The SHA-256 after decompression is
`c21c9feede485603126a60f71ce211e1f7469c6818fd7488a0c2b3e539c2a773`.
The [reader](memory.py) checks both ways of starting the five-bit
registers on these four trials and on the earlier fifty.
