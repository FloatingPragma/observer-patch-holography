# Read two work prices from first replies

**One observer reads the price difference. A second supplies the starting phase needed to recover both prices.** Across 634 surveyed junctions, the same early book can mean two cheap replies or two expensive ones. A later test reverses the order of two outside purchases and makes that ambiguity visible at every junction.

These runs use level-indexed repair v0.1. The final law remains open. Each purchase settles through ordinary service. The laboratory supplies the grants and the cut between purchases. There are no collectors withdrawing drive payments, no masks, no installed delays and no admissions during an exposure. The measured price is the fewest fresh grants at a given station that make it pay the named neighbour first on a separate copy.

## 2a · From a stopped flight to a clock reading

On the [bounded Level 202 panel](CAPTURE.md), a grant released at 2 finishes by paying through 11 and 24 into 43. The reference capture is at 93. Observer 64 hears 43 and 93 as well as a train from 41. For each of the two first replies, count receipts from 41 that precede it. Add one if the responding neighbour ranks ahead of 41 on 64's intake chart. The difference between the two counts equals the difference between the separate prices on all 1,568 exposures. Omitting the chart correction fails on all twelve cases with 41 in the middle.

On the ordinary chart, 64's first five contact bytes `03 02 03 04 05` occur 376 times with both prices one and 163 times with both prices two. We found a second reading after inspecting the records. Subtract one from both counts if 11 first hears 22, and zero if it first hears 24. This recovers both prices on the panel, including 1,090 corrections. This part was retrospective.

On 280 matched comparisons a direct deposit at 43 gives the same price pair as the flight. The next issue by 24 through door zero after the flight, or door two after the deposit, distinguishes the histories. Does the receiver need a record of the route to get the same reading?

## 2b · Hold out eight complete spheres

We [fixed a new two-observer test](SPHERES.md) before acquiring the complete spheres. On Levels 0–3 with seeds 1477 and 2026, 6,768 independent two-grant purchases reveal the first payees. The [selection rule](select_routes.py) keeps every eligible receiver C and unordered pair A, B on these charts. A and B have their first doors toward C. Their donors U and V pay them first. The third neighbour F of C supplies the train. W is a neighbour of F. The first entry at W tells whether F paid before the donors started.

On each of four preparations a separate survey measures each price. Then on another copy admit six grants at each donor, ten at F and two at W together. Each donor has one resident. It pays the selected neighbour once per complete turn. The first payment from a filled trap needs one incoming grant and the first from an empty trap needs two. C opens empty. At most one early payment from F reaches it before the first donor input, so it cannot make either trap issue early.

Count F receipts at C through each first reply, adding one when the reply ranks before F as on the patch. F and the traps send into the same intake. If F serves first it has a one-mark lead. W then receives from F before its own issue. Subtract that bit from each reading. W may keep hearing from F later. Only the first contact enters.

| Levels | Eligible pairs across the two seeds | Exposures | Both prices correct |
| --- | ---: | ---: | ---: |
| 0 | 7 | 28 | 28 |
| 1 | 34 | 136 | 136 |
| 2 | 130 | 520 | 520 |
| 3 | 463 | 1,852 | 1,852 |

Without the rank correction 836 price differences fail. Without the phase correction 2,231 absolute pairs fail. On separate copies with W unfunded, C still predicts every difference. The first panel left a confound. Whenever either trap was filled W received first.

## 2b · Change the phase alone

In the [order test](ORDER.md) two distant purchases have disjoint endpoints and opposite starting sides. No local book orders these two purchases. Their reversal preserves every local contact word before the joint purchase. The laboratory starts the drives together after settlement. Whichever outside payment comes last changes which drive can serve first.

Across **3,949 paired comparisons**, reversing those purchases changed both counts by one. The bit from W reversed on every comparison. The corrected prices still matched both bids. All 634 junctions admitted the outside pair. At each one, the blank in one order and the double capture in the other share the entire C prefix through both first replies. At 154 junctions even C's entire exposure book agrees. The first ambiguity applies to the prefix. Later entries need their own test.

This result limits what an observer can infer from a clock started by the laboratory after a common clearance. The ordering of the restart affects the raw reading without a message in the detector's earlier books. A physical comparison of durations would require a period standard and a local account of the start.

## 1 and 2a · Where the memory of motion survives

At 471 junctions the donors have six distinct working neighbours outside the donors, with just A and B in the detector. Put one grant at each donor and each neighbour, or have each donor pay its trap and supply the other four neighbours directly. Alternatively let each donor pay a full turn. All three openings spend eight.

Each single payment advances its donor's next door relative to the direct deposit. A full turn restores that door and places one unit at each of the same neighbours. Once the same two outside payments have cleared in the same order, all hands, holdings and the next service side agree between full turns and deposits. Each later unmarked issue depends on those data. Matching its recipient and updating both sites preserves agreement. Induction therefore gives the same subsequent contact words for the same purchases. Earlier books and the dates on any retained reports can still differ.

In **942 comparisons** the entire new clock and bid books agree between full turns and direct deposits. The first donor issue distinguishes every single-payment control. A detector can read the stored work without identifying what carried it. [The two-capture detector](../../../../../../../particle_identification/energy/rest_pair/pulse_price/README.md) tests that distinction on a different bounded Level 202 apparatus.

## Reproduce

Run `python -IBS capture.py` and `python -IBS spheres.py`. The [price reader](weigh.py) uses the local contacts. Separate bid and chart checks match issues and receipts on both sides. For native replay run `python -IB acquire_capture.py`, `python -IB acquire_spheres.py` and `python -IB acquire_orders.py`. Each repeats with the service enumeration reversed. The counts cover the declared finite menus. They give no error rate on other openings.

| Archive | SHA-256 |
| --- | --- |
| [Bounded patch](capture.json.gz) | `33bd260455e7fe9cb606f1bb2bca8514662cfa13a9591ea772b89e1d42f4ace7` |
| [Surveys, bids and held clocks](spheres.json.gz) | `5fcff682a4c964f0e5d95bd00de0fcdc6d23cea500b2b245c8ff919f7687aa0d` |
| [Order and deposit controls](orders.json.gz) | `3bf4f86cfcc2ff21133ecdf2b3ab450763586ff98d07eb0e7df84abbbe24df6b` |
