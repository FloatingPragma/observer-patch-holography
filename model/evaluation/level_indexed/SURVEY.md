# Which contacts can the readers recover?

**Level-indexed repair v0.1 · 1 and 2b.** A reader sees the side it
pays and the slot where it receives a payment. Who is at the other
end? Pooling the first few entries from a series of preparations
recovers every working contact on three published charts. Even the
slot at the far end is determined. That lets the readers choose
[minimum panels](PANELS.md) and predict the order of payments on
a new release.

The apparatus supplies stable anonymous names, a list of working
registers, repeatable resets and independent grants. The service rule
is known. Every working register has one to three distinct working
neighbours. Working contacts are reciprocal and cross between two
alternating groups. Every connected component can pay a collector.
Each register has three sides in a fixed cycle. It keeps one resident
and pays up to three extras per visit. Within a visit to the other
group it records incoming payments in fixed slot order, starting at
slot zero with no gaps in the assignment. An idle payer keeps its slot.

The [reader](recover.py) receives no neighbour table, compact address,
hand, group, receipt priority or visit number. It needs no timing or
source labels. The [apparatus](survey.mjs) shuffles names once per
chart and returns local reports from complete settlements. The readers
can pool their reports. The law has yet to supply that preparation,
reset and comparison procedure to its inhabitants.

## How to read both ends

1. Give each register three extras. Every register pays all three
   sides on its first visit. Only the second group starts with
   receipts because every register has a working neighbour.
   The first debit gives each register's starting side.
2. Give the first group binary names, using one plus each zero-based
   anonymous index. For each bit give these registers three extras
   for a one and none for a zero. Give the second group one extra
   each. Their first debit ends the observation even when they got
   no receipts. Each receipt slot spells the name of its payer.
   Zero means an absent slot. Repeat with one and two extras at
   every first-group register. The smallest grant that reaches a
   slot gives its side's rank in the payer's cycle.
3. For the reverse direction, give different colours to second-group
   payers that share a recipient. Each has at most six such rivals,
   so seven colours suffice. In anonymous order take the first free
   colour. Give the first group no extras. Give the second group
   three each except for one colour, which gets zero, one or two in
   successive preparations. A first-group recipient with at least two
   neighbours must hear another payer on the first pass. Its next
   debit ends the block. The missing slot identifies the tested payer
   and the onset again determines its side.
4. A first-group register with a single neighbour lacks this second
   witness. A later receipt could masquerade as an immediate one.
   Here each such neighbour has three working contacts and only one
   such leaf. Its last unassigned side must reach slot zero at the
   leaf. The reader rejects cases where this argument fails. All
   remaining unassigned sides pay the collector.

For $N$ working registers and $c$ colours the procedure takes
$\lceil\log_2(N+1)\rceil+3+3c$ releases. This is an upper bound.
It counts preparations. Every one requires a complete settlement
in this experiment.

## Predicting a release

The [scorer](survey.py) computes both sets of forecasts before
asking for the contact check or any test records. On each visit,
write the next debit sides in cyclic order up to the available
surplus or three, whichever is smaller. Each working side sets one
bit at its recipient. Write those credits in slot order and increase
the available surplus there. Because the groups are disjoint, this
step reproduces every next local payment given the previous ones.
It predicts the three low bits of every entry. The five label bits,
copied pages and stamps are outside this prediction.

Give 3,761, 29 and 111 extras at names 7, $\lfloor N/3\rfloor$
and $N-2$. Keep all other registers at one resident. Compare the
SHA-256 of each predicted opcode sequence to its settled record.
Then reverse priority at every recipient while keeping the grants,
contacts and starting sides fixed. The last column counts registers
where even the **original** prediction survives reversal.

| Opening | Calibrations | Calibration payments | Test payments | Matching registers | Ties |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 0 | 24 | 33,737 | 124,634 | 38 / 38 | 0 |
| Level 4 | 38 | 356,138,076 | 2,700,318 | 10,200 / 10,200 | 0 |
| Bounded Level 202 | 34 | 100,000,716 | 1,185,265 | 6,426 / 6,426 | 368 |

The 368 ties include 269 silent registers, 77 active registers with
one working neighbour and 22 that heard only the middle slot of three.
Silence gives no positive evidence of priority. Replacing slot $s$
at a recipient of degree $d$ by $d-1-s$ predicted every control word.
Total payments alone missed the change on all three charts.

A second comparison uses 1,000, 207 and 53 extras at names 0,
$\lfloor N/2\rfloor$ and $N-1$. Its Level 0 outcome was already
known from an earlier test. Both orders again matched their forecasts.
The two orders tied at 0, 0 and 605 registers respectively.

The recovered contacts alone gave disjoint boundary rows and covering
panels of equal sizes 6, 120 and 246 respectively. The third result
depends on the patch cut. These are service contacts. Their recovery
establishes neither spatial distance nor elapsed time. The final law
remains open.

## Check the records

Follow the [replay instructions](README.md#replay). The
[saved results](survey.jsonl) include the Level 0 reports in probe
order. Each pair holds a digest of the grants and the reports.
The first report at each register is its first side and whether any
credits preceded it. Later reports are slot masks before the first
debit, with null for no debit. The [offline check](test_survey.py)
reconstructs that chart and checks both predictions for each release.

The full replay also checks the larger charts. It compares all
contacts with the apparatus after inference and checks each register
separately. A seal covers the full tape including labels. The releases
digest covers the ordered calibration kinds, seals and payment counts.
The responses digest covers the grant digests and reports. The
certificate digest covers the disjoint row indices and panel. Each
forecast digest covers the register digests in anonymous order. Lists
and objects use compact JSON with sorted keys.
