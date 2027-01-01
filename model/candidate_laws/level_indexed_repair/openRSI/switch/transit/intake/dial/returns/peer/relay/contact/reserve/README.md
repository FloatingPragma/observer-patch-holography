# How much reserve lets an observer distinguish two equal payment sequences?

**2a and 2b · bounded Level 202 · seed 1477 · q97.** Observer 69 sees the same three issues and two receipts twice. With one extra unit at the start of each comparison, it issues **four times versus three** before the next receipt. This prediction passed on all 93 eligible pairs with that five-entry sequence. Across the larger panel a two-unit test at 69 and 96 recovers an increment of the longest payment chain in all 785 available comparisons.

[Original purchases](../ROUTE.md) · [Earlier local rules](../COUNTING.md) · [Native intervention](acquire.py) · [Records](stops.json.gz) · [Independent reading](check.py)

## Preparation and readings

Use [menu F](../ROUTE.md#first-forecast-from-170-alone), ordinary priority, with 96 and 69 as registered readers. Begin on opening A after 18's credit 57. Move one unit of the original funding from 46 to 14. Add one each at 0, 5, 12, 14, 25, 27, 29, 31, 50, 54, 71 and 168. Take F base or add one more unit at any of the 160 listed occupied sites other than 131 and 170. Credits below are each observer's own lifetime receipts. A minus sign means an outgoing payment. A plus sign means an incoming payment.

The test uses matched copies. On the ordinary copy, find the end of an intake at one of the five specified credits, followed by issues and a further intake. Record the payers of that next intake. On a second copy give **the reader itself** a grant at the starting close. Stop after the first complete intake by which every original payer has paid at least once after the cut. Equivalently, require the next directed ordinal from each of them, measured from the unchanged prefix. Count all own issues up to this stop. Include a new payer if one appears. The rule requires the local list from the ordinary copy and the ability to recognize an intake boundary. It does not require the length of the original chain.

For the comparison target, join the unperturbed books. Start each chain count at zero at the purchase. Copy the count at each issue. On receipt take the maximum of the recipient's existing count and one plus the count at the matched issue. Subtract the count at the starting close from that at the next close. This is the difference of two longest-chain counts. Their maximizing paths can start at different stations. Use no elapsed time or simulator clock.

## The two-unit test

**Three issues identify an increment of two. More than three identify an increment of four.** The exact table is a calibration on this panel. Each row gives the counts for three grant sizes on separate copies.

| Original chain increment | With two units | With three | With four | Comparisons |
|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 3 | 372 |
| 4 | 4 | 5 | 6 | 137 |
| 4 | 5 | 6 | 6 | 276 |

A visit can issue at most three times. A fourth issue therefore witnesses another visit even if no receipt occurred between the visits. Fewer issues alone do not exclude an unproductive visit. The joint calculation on the original profiles establishes the converse classification on this domain.

The endpoint matters. In 135 two-unit tests the first receipt comes after three issues but the named payers are covered only after five. On F base at 69[91] the new word is `−96 −44 −98 +98 −96 −44 +44 +96`. Stopping at the first receipt would give the short answer. An active grant changes the experiment.

**Why keep the reference copy?** At 69[91] both F100 and F102 begin the two-unit response with `−44 −98 −96 +96 +98`. F100 has covered its original payer 96. F102 expects 44 as well and continues `−44 −98 +44`. A reader of the common prefix alone cannot decide when to stop.

## What one unit can do

At 69[73] and 69[82] the original word `−98 −96 −44 +44 +96` occurs at both stops on 93 of the 126 [eligible F preparations](../COUNTING.md). The ordinary first visit already uses all three doors. An extra unit cannot alter its payees. At the first cut a further issue to 98 appears before any new receipt. At the second there are only the three original issues before the first receipt. All 93 pairs pass. On F164 and F209 the equal blocks are shorter. The grant gives three issues before the first receipt at both cuts, but four versus three through the reference payers.

**A sharp information limit.** Use only the completed one-unit sequence of signed partners, stripped of the starting credit, purchase name and reference word. Predict the larger increment if any of the following holds.

* There are more than three issues.
* A new issue follows a receipt within the sequence.
* The reader receives from both 69 and 71.

This rule fits all 629 available stops on the eligible menu. On the remaining 156 it misses seven. No common reader of that signed word alone does better on this panel with equal weight per stop. The word `−131 −71 −69 +69 +71 +131` occurs 137 times with increment four and seven times with increment two. All other one-unit words have a single answer. Thus even allowing randomization costs at least seven errors in expectation.

With the original word also given, the best error is five. For example, 96[69] on F98 and 96[81] on F base have the same ordinary word `−131 −71 +71 +131` and the same one-unit word above. Their increments are two and four. With the observer and starting credit supplied, the ordinary signed word still incurs four errors but the one-unit word allows zero. These are minima over finite lookup tables. Two units are minimal for perfect decoding **from the completed response word alone** over all 785 stops, with the same paired stopping rule. The result permits a cheaper test when the observer keeps its starting credit.

## Forecasts and controls

The four-unit predictions on the previously eligible F menu were fixed before native acquisition. The base readings below and the counts across the 126 purchases agreed in both traversal orders.

| Observer and credit | F base through the original payers | Three issues | Six issues | No cut |
|---|---|---:|---:|---:|
| 96[69] | `−131 −71 −69 +71 +131` | 126 | 0 | 0 |
| 96[81] | `−131 −71 −69 −131 −71 −69 +69 +71 +131` | 1 | 125 | 0 |
| 69[73] | `−98 −96 −44 −98 −96 −44 +44 +96 +98` | 0 | 126 | 0 |
| 69[82] | `−98 −96 −44 +44 +96` | 126 | 0 | 0 |
| 69[91] | `−96 −44 −98 +98 −96 −44 −98 +44 +96` | 7 | 118 | 1 |

F315 gives three at 96[81]. F211 lacks the close at 69[91]. The base word at 69[73] is an additional measurement. The base one-unit separation and its extension to the 93 matching pairs were forecast. The full two-unit classification and optimal one-unit reader were found by examining the results. Across the entire 161 purchases, 20 of 805 requested cuts lack the required comparison. None is scored as a zero.

**Scope.** The added issues reveal a difference that the two local sequences on the ordinary copies can hide. The chain calculation uses only matched payments. It does not set a proper time per visit. The active test changes the later history and does not refute a rule restricted to the earlier undisturbed stops.

Run `python3 -IBS check.py` here for the archived check. Run `python3 -IB acquire.py` with the model dependencies to repeat 3,140 interventions in each traversal order. The acquisition compares every unperturbed continuation with the [original books](../addition.json.gz), checks untouched local prefixes and reproduces the decompressed archive byte for byte.
