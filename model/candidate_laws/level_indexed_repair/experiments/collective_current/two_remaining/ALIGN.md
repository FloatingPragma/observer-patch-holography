# Can the observers place the reunion without the laboratory cuts?

**Seven local books suffice.** Begin with credit 95 at
123598. The seven observers agree on where both gaps went
and which intake at 123597 brought them together. In a
separate comparison, three immediate returns between the
same two stations span two, three and one receipt credits.

This is [level-indexed repair v0.1](../../../SPEC.md). The
final law remains open. [Plan](ALIGN_PLAN.md) · [Reader](align.py) ·
[Ordinary books](moments.json.gz) · [Extra neighbours](neighbours.json.gz) ·
[Acquisition](align_run.py)

## 2b · How the readers compare their books

Use the [ordinary preparations](MOMENTS.md). Erase the
laboratory marks dividing each book. Start with the ordered
issues and receipts, known lanes, door order and priority.
Match directed contacts by ordinal, including their five
label bits. Assign comparison number one to the first
departures on lane zero. This fixes a convention for order.
There is no physical time origin in the calculation.

With stock four every working station first pays through all
three doors, on comparison one or two according to lane.
A working neighbour therefore supplies a first intake on
comparison two or one respectively. After that, use two
consequences of the [service rule](../../../RULE.md).

1. Consecutive receipts form one intake. Each nonempty
   intake funds at least one issue immediately afterwards.
   Two intakes therefore have an issue between them.
2. Count the uninterrupted issues after one intake. The first
   three or fewer leave one comparison later. Any further
   issues must come from earlier reserves. Each subsequent
   triple or final partial group follows two comparisons
   later. An empty sending visit would exhaust the available
   balance and require a new receipt before another issue.

For each matched payment equate its sending and receiving
comparison numbers. Thus a receipt and the intake funding
its payer differ by one, three or another identified odd
number. Propagate these differences in either direction.
On a complete ordinary sphere every recorded intake connects
back to the opening. Follow any payer back to its own earlier
intake or to its first payment. Each step strictly decreases
the true comparison number, so this process terminates.
No global timestamp needs to be recorded.

A partial group of observers can miss a payer. If m issues
separate consecutive local intakes, the second comparison
number exceeds the first by at least $2\lceil m/3\rceil$.
Apply these lower bounds in the forward direction and to
the negative numbers in reverse. Use an additional reading
only when upper and lower bounds coincide. An unplaced
reading means that this procedure has left a tie.

## The seven readers

On the ordinary Level 202 region with seed 86103, use only
the two lanes and contact records at the following seven
addresses. The entries give the last credit in each affected
intake. The first line is the start of the search.

| Relative comparison | Left | Right |
| ---: | --- | --- |
| 0 | 123598 at 95 | same |
| 1 | 123595 at 90 | 123597 at 110 |
| 2 | 123610 at 107 | 123598 at 97 |
| 3 | 123615 at 115 | 123593 at 86 |
| 4 | 123608 at 118 | 123598 at 99 |
| 5 | 123597 at 114 | same |

The calculation places the start at comparison 76. It checks
the skipped sides, both ends of each contact and the absence
of spare reserve at every destination. Only 129330 paid
123597 on the last line. The sole immediate payment out
went to 123598. Two late entries at 123593 remain unplaced
by the seven readers, after comparison 98.

This comparison uses all seven original books. The
[shortfall detector](MOMENTS.md) has a different information
budget. It takes aligned reports and withholds the seven
target counts. The two successful tests do not establish
both restrictions at once.

## 2a · What the return clock reads

Compare 123597 (Y) with 129330 (Z), 123598 and 123608.
These four readers place every recorded intake in their
comparison. Use the ends of intakes at Y. Each row gives
an immediate payment from Y to Z and an immediate payment
back. Each ticket number counts one direction only.

| Credit at Y | To Z | Back from Z | Next credit at Y | Increase |
| ---: | ---: | ---: | ---: | ---: |
| 108 | 37 | 38 | 110 | 2 |
| 110 | 38 | 39 | 113 | 3 |
| 113 | 39 | 40 | 114 | 1 |

Through 123608 the first two intervals also have independent
two-contact routes. These paths certify their common
endpoints. A fixed number of credits per immediate return
through Z fails. The three returns need not take equal
physical time. Even a common positive change of scale
preserves the comparison numbers and every ticket.
[Repeatability of contact delays](WORDS.md) is a separate
physical premise. [Funding one arm](REUNION.md) is a
separate preparation.

## Coverage and replay

| Ordinary readings | Whole Level 2 | Bounded Level 202 |
| --- | ---: | ---: |
| Original books | 3,828 | 5,472 |
| Nonempty intakes | 191,321 | 272,894 |
| Placed by matched differences alone | 191,321 | 272,740 |
| Further intakes placed by local order | 0 | 141 |
| Further intakes placed with nearby books | 0 | 13 |
| Wrong if every opportunity had an intake | 640 | 3,834 |
| Entries checked individually after cut 56 | 494,906 | 678,512 |

All 1,173,418 individually checked entries agreed. Earlier
entries were checked only for inclusion by comparison 56.
The counts include both ends of internal tickets. The check
uses recorded prefixes retrospectively. It supplies no forecast
of future measurements.

The last thirteen unplaced intakes affected 22 entries on
the outside ring at six addresses. We selected them after
the first analysis. The native follow-up acquired 64 nearby
books on each opening. Using the first nine outside neighbours
placed 20 entries. Adding eleven more placed all 22. The
other two rings were unused. Each check used the original
books within five contacts of the six addresses. No end of
file was used as a clock mark.

Run `python -IBS align.py` here with Python 3.11 or later.
With NumPy and a C compiler, `python -IB align_run.py`
repeats the follow-up on seeds 86101 through 86106.
The two radii 122 and 124 about home 61797 agreed through
100 half-services with independent work reversed. Each
region settled. All extra addresses lie within 21 contacts
and $100+21<122$. The [locality check](joint_sphere.py)
covers matching openings from Level 9 through 202. The
uncompressed supplement has SHA-256
`646877a4cd407be14c1553498a82cc98a54be51c2a8c9f612c5b4cdaed9523ea`.
