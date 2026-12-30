# Can R and B use different payers on the priced release?

**The two original flights admit a second payer. Transferring these clocks across traffic radii requires changing their relative period.** R (62742) counts receipts from F (62737) and B (62832) counts receipts from 62839. These clocks admit one rate and offset across both original radius-52 priced flights. Their common allowed range is exactly 191/189 < T_B/T_R < 214/211. On each of the eight tested trains individually this same distinct-payer choice admits positive uniform periods. Seven other distinct-payer assignments fail even within each individual train.

## Two held alternatives have incompatible rates

Count the first receipt from the selected payer as tick 1. Through R and B's signed receipts and the matched payments of 55 other observers, observers can compare the following events. The keys are traffic radius and native ordering. The observations require neither a scheduler date nor repeatable passage times.

| Held release | Observed causal ordering | Necessary period ratio t = T_B/T_R |
| --- | --- | --- |
| 48/1 | B₁₉₆ precedes R₁₉₈ and R₂₆₇ precedes B₂₆₄ | 68 B periods contain 69 R periods, so t > 69/68 |
| 60/1 | R₁ precedes B₂ and B₂₃₈ precedes R₂₄₀ | 236 B periods fit inside 239 R periods, so t < 239/236 |

The required lower bound exceeds the upper. Even if each run sets a fresh relative offset, the distinction holds. If each clock really runs uniformly within each preparation, its relative period must increase by more than 8/4063 (about 0.197%) from 60/1 to 48/1.

## Frozen predictions and a common-payer control

On 52/0 fix rate 1 when possible, otherwise the midpoint of the allowed rate range. Then fix the midpoint of the allowed phase range at that rate. Assign times i to R tick i and b + jt to B tick j. The distinct-payer setting (t,b) = (8423/8316, −3485/4158) respects all causal comparisons at 52/1 and 56/0. Five of seven held preparations give a contradiction to this fixed setting. These are retrospective, withheld preparations in an already published archive. The predictions concern order.

With F paying both receivers, t = 1 and b = 1/2 fit the training history and all seven held histories. Within one phase convention, the full eight histories permit exactly 301/302 < t < 303/302. This controls for the ability to transfer a setting at these particular stations. A repeatable common *proper* time, physical synchronization of their payers and a period comparison to 1950's separate guide remain open. The positive two-station reading at W (63119) and R from Mario's earlier experiment uses different receivers and remains valid.

## Reproduction and scope

Run `python3 -IBS payers.py` here. Requires Python 3.10 or later and the standard library. The original arms/flights.json.gz is SHA-256 821cfd1fddd72f6bf472c297f7a40c8da6f7ae74c81960a255b284075e40da86. The reader joins 17 central books and the 51 outer books, requiring exact equality on the 11 overlaps. On the two priced flights it also checks all 17 books against the original marked release with marks removed. All eight use the same gap-2, three-path preparation and keep every signed entry through settlement. Only the original two flights have the earlier per-leg price experiment.

For each receiver the native journal lists three neighbours who can pay it. The nine assignments include eight with different payers. Each same-station order and matched sender-issue-before-recipient-receipt gives a strict inequality. Propagate maximal predecessor tick indices through the directed acyclic graph for each of the six possible receipt clocks. Every observed Rᵢ preceding Bⱼ requires b > i − jt. Every Bₖ preceding Rₗ gives b < l − kt. Each lower bound must be below each upper bound. Eliminating b this way gives the exact open interval for positive t. Conversely, any allowed t has a phase between the lower and upper bounds. A finite partial order with strictly increasing dates on its marks extends to all unmarked entries by inserting them topologically between their dated predecessors and successors. The reader verifies the four critical paths independently by breadth-first search.

Comparisons are conditional on uniform intervals for every receipt from the selected payer at a named receiver. Different payers can still depend on one another by ordinary service. This test does not decide every possible observer clock.
