# A second observer times two returns with a different moving unit

On the bounded Level 202 flight, observer 72 received three payments from 51 at its own credits **1744, 1747 and 1750**. Between the first two, Ada (observer 0) received **zero** payments. Between the next two, she received **three**. Every one of those three ticks was financed by the original unit at 49. The grant at 51 created the measured excess current. With that grant withheld, Ada still records the same three ticks on the same tickets. Her entire 3,931-entry expanded journal agrees through clearance. Ada supplies the independent ticks. Matching paid tickets through the intervening observers' journals puts them between 72’s receipts. [Native journals and received pages](native.json) · [Paid causal paths and funding check](witness.json)

## What the observers can compare

Start on the measured seed-1499 cut after 72’s side-2 ordinal 581 has reached 49. Keep the original unit at 49 and the existing reference grant at 72. In the exposed arm, give one more unit to 51 after its entry 3483. In the dark arm withhold it. Allow ordinary repair to clear. This is a comparison of 2a, clock readings on the same excitation, and 2b, the shared order identified by matching local entries and paid tickets. [Flight and opening](../../FLIGHT.md) · [Protocol](PLAN.md)

| Payment from 51 to 72 on side 2 | 51’s issue credit | 72’s receipt credit | Intervening ticks on Ada's clock since preceding receipt at 72 |
| --- | ---: | ---: | ---: |
| Ordinal 582 | 1740 | 1744 | First observation |
| Ordinal 583 | 1743 | 1747 | 0 |
| Ordinal 584 | 1746 | 1750 | 3 |

The joint books put 72's receipt of 583 before Ada’s first tick and her third tick before 72’s receipt of 584. Ada’s ticks are credits 1954, 1955 and 1956 on payments (3, side 2, ordinal 658), (5, side 2, ordinal 646) and (7, side 0, ordinal 652). Those are **all** her receipts from the common cut through collection. The attributions test allows any spendable unit present to pay, including a delayed grant only after its local admission. The original at 49 is the only possible payer along each of these three tickets. The same zero and three hold when 51 identifies the endpoints by its issues. No event needed a clock outside the observers’ records.

The independent verifier builds the graph anew from compact words. A same-station span uses that observer's journal order. A step between stations must match a paid issue to its intake. Chaining these comparisons proves the two bounds, and trying every position of the target events relative to the clock ticks gives the same answer. The native reacquisition additionally compares every expanded entry at 0, including its foreign clock reports, and all ten page slots and both relayed marks on the three new receipts. [Causal certificates](witness.json) · [Native check](native.py)

**Which observers have to compare books?** On this preparation 18 complete compact journals are necessary and sufficient to put Ada’s ticks between 72’s locally identified receipts. Nineteen also match the three issues at 51. Even with every other journal, omitting station 34 allows all ten possible nonnegative pairs whose sum is at most three. [Minimum panels and paid links](panel/README.md)

## A held whole-sphere reversal

On the complete seed-2713 Level 0 sphere with reverse priority and background grants at 0, 1 and 8, deposit an extra unit at 19. Station 19 pays 10 through door 0 on ordinals 33, 34 and 35. Its credits are 93, 96 and 99. Station 10 receives at credits 100, 103 and 106. Bea (station 11) instead has **exactly three then zero dark-matched ticks** in those intervals. They are her credits 98, 99 and 100. Her expanded journal through entry 202 and the pages and clock marks she receives up to that entry match the dark control. All three occurrences survive withholding 19’s grant. On the funded run any one of the three can be financed by 0, 1 or 19. Attribution is stronger for Ada on the bounded flight. [Reference and joint books](../held-flights.json.gz) · [Independent checks of both cases](witness.py)

## All measured return intervals

The census keeps all 123 recorded comparisons. For every pair of successive issues on one payer and door it also examines the corresponding pair of receipts at the neighbour. It enrolls all participating stations’ receipt clocks. A qualifying exterior tick is strictly between the two endpoints in their causal order, occurs in the dark arm with the same ticket, credit and payload, and belongs to a third station outside both the contact and the extra donor. Its complete local compact prefix through that tick must match, including the version, all prior words and the ticket identities implied by those words and the common opening. The expanded page and relayed-clock comparisons above were run on selected witnesses. [Full counts and clock ranges](results.json) · [Census reader](census.py)

| Preparation | Same-door intervals | With an exterior tick on an identical compact prefix | With two successive such ticks at one station | With an identical-prefix tick at Ada or Bea |
| --- | ---: | ---: | ---: | ---: |
| Complete Level 0, 80 earlier comparisons | 0 | 0 | 0 | 0 |
| Held complete Level 0, 38 donors | 394 | 103 | 91 | 16 |
| Bounded Level 202, five comparisons | 60 | 60 | 51 | 38 |

Each count in the table holds separately for issue-to-issue and receipt-to-receipt intervals. Many windows share tickets. Among the nine payer–door histories with three successive issues, eight admit an exterior observer with disjoint possible dark-matched tick counts across the two intervals. For 12 → 23 in the remaining history, the first two changing clock reports can already be explained by the delivery of older news. [The mixed positive and null controls](../relayed_marks/README.md)

For the nine histories, the exact range uses only two chains of ordered records, the target returns and one observer's eligible ticks. The records bound how many of its ticks can precede each return. Enumerate the nondecreasing placements within those bounds. Every such ordering extends the induced order on the two chains to an ordering of the full finite event set. An independent check adds the proposed comparisons to the full graph and tests it for cycles on the two tabulated examples. The counts are exact on their preparations. Neither tick source has an independently established uniform proper period. OW-03 still needs a phase-sensitive observation at an energy-calibrated frequency on the returning excitation itself.

Run `python3 -IB census.py`, `python3 -IB native.py` and `python3 -IBS witness.py` in this directory. The first two use the candidate's dependencies. The independent certificate reader uses the Python standard library.
