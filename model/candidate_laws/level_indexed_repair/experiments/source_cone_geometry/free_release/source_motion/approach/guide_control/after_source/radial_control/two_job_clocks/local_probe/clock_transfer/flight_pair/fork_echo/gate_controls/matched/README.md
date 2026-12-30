# Price a prompt echo before using it as a ruler

**O can ask for the price of an immediate reply before measuring its round trip.** Y records O's request. The laboratory then adds a specified amount of work at Y on a separate continuation. O, F and P each record whether Y paid them. In 32 preparations at a new launch gate, the earlier calibration correctly predicted who would receive each payment at all four grant settings. A fully funded reply was O's next incoming entry in every preparation.

## Why the old echo looked so long

All entries below use the ring guide, 222 funding and the long first flight. K labels a pilot payment in O's own notebook. An entry in interval K40 falls after receipt 40 and before the next pilot receipt. C's price is the least grant needed to obtain one signed payment from C at the time of Y's query, on a disposable copy. The prompt price is the extra work required at Y after the laboratory's already scheduled work. It purchases a reply at Y's next issuing visit.

| Gate | C | Price at C | O sends in | O hears ordinary reply in | Least prompt price at Y | O hears purchased reply in |
|---|---|---:|---:|---:|---:|---:|
| K21 | Vacant | 2 | K22 | K32 | 3 | K22 |
| K21 | Occupied | 1 | K21 | K21 | 0 | K21 |
| K39 | Vacant | 2 | K40 | K42 | 1 | K40 |
| K39 | Occupied | 1 | K39 | K129 | 3 | K39 |
| K73, held | Vacant | 2 | K73 | K128 | 3 | K73 |
| K73, held | Occupied | 1 | K73 | K129 | 2 | K73 |

At K39 with either ring holding, O issues exactly **one** other payment after sending its query and before recording Y's purchased reply. Why do the prices differ? With one grant the vacant reflector pays O. The occupied reflector pays F. With two grants the occupied reflector pays F and P. Three grants give O its reply on both preparations. On the bypass the first grant buys O's reply in both. Withdrawing the extra grants makes both ring reflectors silent on this visit and reproduces the ordinary book to that cut. The large delay of the unfunded occupied echo can disappear under a change of reflector service alone.

## How the observers calibrated the service

* Before the experiment, try different purchases on separate identical copies of Y until all three neighbours sign for an outgoing payment. With positive least price m, Y started with S₀ = 4 − m units. The signed turn also gives the ordering of the three doors.
* Count Y's receipts and issues from there to the query. Add the laboratory's admitted grants and subtract the payments the laboratory has already collected. This gives the work S available at the response. The collection and funding accounts belong to the apparatus. Y's ordinary words alone omit them.
* Use Y's last outgoing door to locate O in the next turn. If O is the kth neighbour, starting at one, the predicted extra price is max(0, 1 + k − S). Y retains one unit on payment. A purchase of n releases the first min(3, max(0, S + n − 1)) doors on this visit. Each neighbour confirms its own receipt with the complete payload of the request.

The K73 comparison uses both guides, both C holdings, both O grant patterns, and four earlier free-flight preparations. On the ring, six of the eight vacant preparations cost three grants and the remaining two cost one. Six occupied preparations cost two and the other two cost three. The bypass reproduces the vacant distribution on either holding. Every one of the 128 held signed recipient lists and all 96 individual least prices agree with the forecast. The same rule also reconstructs the 256 dose outcomes at K21 and K39. A separate disposable bid at C still reads two grants vacant and one occupied on all 96 preparations across these three gates. The priced source survives the ranging intervention choice up to the common pre-intervention cut.

## What the ruler resolves

O admits four ordinary payload bits and the same fresh identification bit at launch. Every Y records the complete five-bit payload 31 on the O inlet. O reads its reply specifically on the Y inlet. F and P independently identify their payments at Y's other exits. The full three-grant dose always produces one such receipt at each neighbour. The width-18 K39 books reproduce width 14 byte for byte. These are local Level 202 patch continuations with supplied laboratory work and shutters.

With sufficient funding, O hears its reply **before receiving even one other payment**, across 128 preparations at K21, K32, K39 and K73. The number of intervening K marks is exactly zero. Under a continuous interpolation with one unit per O pilot period, the outward journey, Y's prompt response and the return together take strictly less than one K period. Half the two-way duration, O's radar convention, is strictly below half a period. If the same K unit is used across holdings, a difference of either sign below one period in total propagation time still fits this upper bound. Earning a positive minimum transit or attributing the price difference to gravity requires an independent sub-period calibration.

The original unfunded records also support a passive check. Among 2,364 paired gate openings for which both arms have a direct return, 114 pairs have the identical signed door sequence at Y from receipt through issue. O counts the same number of intervening K marks in every such pair. At K32 on the 222 ring the standardized queries and all intervening Y words agree byte for byte. Y receives and issues within F33 in both cases. O dates the vacant pair at K32 and the occupied pair at K33. Counting from the actual departure gives zero intervening K marks in both. F and P's additional receipts check the purchased response, while a clock phase below the spacing of their marks requires a separate reading.

## Can a third station identify a change in travel time?

There is an exact four-payment check. Driver 8 issues X's first pilot to station 15 and then pays a shared neighbour W. W records that payment before a payment from F. F pays W before issuing its first pilot to Y. If every contact takes the same positive time, these local orders imply that X's first pilot arrives **before** Y's first F pilot. For example, W has address ending in 788049 on the vacant 222 ring. Representing the two first pilot receipts as simultaneous therefore fails under that common contact assumption. The underlying four receipts use only local orders.

Two other assignments fit all 173,836 notebook words in the 32 ordinary histories, including all 86,854 paired transfers. In both, represent O's jth K mark by j, Y's F mark by j − ¼ and station 15's X mark by j − ½. A duration of 1/64 K period for *every* recorded link respects every observer's order, as does 1/8 period on every link. The same two choices fit every enrolled link on the O/Y/F/P/K books through the funded reply branches. These assignments are alternative descriptions of the observers' comparisons. Using the first on both holdings, the second only on occupied runs, or the second only on vacant runs gives precisely the same records. The corresponding change in total time in transit can be zero, +7/32 or −7/32 K period. The angular response and the prompt contact price remain measurable in each description.

## Replays

Run `python3 -IBS all_links.py` for the full signed timing witnesses and `python3 -IBS read.py` to check the signed tickets, prices, controls and passive matches. For a native replay, use RER's Python environment and run `python -IB acquire.py GATE` for 21, 32, 39 and 73, and `python -IB acquire.py 39 --wide` for the other collar. Add `--meter` at 21, 39 or 73 to replay the independent pre-response work bids and laboratory accounting. Run without `--record` to verify against the saved books. [Registered comparisons](PLAN.md) · [Earlier flight and mirror controls](../README.md)
