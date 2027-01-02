# Which reply reaches the buyer next?

**2a and 2b · Level-indexed repair v0.1.** A counting rule on the [work path](../README.md) predicted every reply on 36 runs of 1,100 purchases. Two different delays at the far end could give the same reports. Moving the buyers inward separated them. The [complete small spheres](ECHO.md) test a different prediction of the same local timing rule, including the point where a distant change first becomes visible in ordinary traffic.

The buyer measures a purchase by its own outgoing doors. A date carried by a payment counts receipts at its author. A local price can reproduce the buyer's count over a whole period and miss **every single step**. Proper time, a metric governing both matter and free fall, and the final law remain open.

## A path with live replies

Use the eight working registers Q–P–U–B–W–D–H–J. Start from placement 1, seed 1477, one resident at each, with blank labels. Keep the listed contacts and send other payments to the collector. Keep the native cyclic order. These are supplied instruments.

| Layout | Registers in order |
|---|---|
| Level 2 | 25, 2, 7, 0, 33, 96, 129, 64 |
| First bounded 202 | 19, 8, 3, 0, 5, 12, 27, 44 |
| Second bounded 202 | 134, 101, 76, 107, 138, 179, 224, 183 |

Give Q and P 4,200 extra units each at opening for L, H and J for R, or all four for X. There are no later grants. Use both receiving priorities. Use the native hands and a second setting with each register pointing to the preceding site, Q pointing to P. A third setting for L and R points passive sites first along the direction of travel, with the last site facing back. On R this repeats the second setting. We retain the repetition as a control.

On L count triples at buyer P. Call Q its partner. On R use H and J with the path reversed. Each triple pays the partner, the first passive neighbour and a collector. The partner pays every time too. Record whether the passive neighbour pays back in the intake following each triple. Separately, when the partner hears from the buyer, read the latest dates from the second, fourth and sixth passive stations. Each registration uses a fresh copy. All eight ordinary books agree across those copies.

## Predict the sequence before reading the reply dates

Write $F_i(n)$ and $R_i(n)$ for cumulative forward and reverse payments from passive site $i$ through the response to purchase $n$. Count from the buyer outward. Start at zero, with $F_0(n)=n$ and $R_7=0$. Given a door's offset $a$ from the initial hand, starting at zero, its count among $s$ issues is $p_a(s)=\lfloor(s+2-a)/3\rfloor$. Use

$$
s_i(n)=F_{i-1}(n)+R_{i+1}(n-1),\qquad
F_i(n)=p_{f_i}(s_i(n)),\qquad R_i(n)=p_{r_i}(s_i(n)).
$$

Omit the last forward count. The buyer's answer is the increment of $R_1$. Each passive station receives at most two payments together and can spend both at its next opportunity. The contact lanes alternate. A forward payment can continue through the next station. A return from there joins the next forward group. Induction along the path and then in purchase number gives the recurrence. The index tracks dependence on the buyer's payments. No other observer is assigned that clock.

To predict the dates, keep the latest report each reverse door sent. On a reverse issue substitute the issuing station's own intake count at its position and copy the deeper dates from the latest incoming reverse report. Every path from those stations to the buyer crosses this door. The partner's $n$th receipt from the buyer carries the report available through $n-1$.

| Rule | Incorrect replies out of 39,600 | Runs with every reply right |
|---|---:|---:|
| Clear each purchase fully before admitting the next | 9,160 | 0 |
| Use the next group | 0 | 36 |
| Give every return one extra group | 4,850 | 6 |

The clearing calculation uses the least solution of the same cumulative equations with the current reverse totals. It starts at the preceding cleared totals and repeats until unchanged. The two constant delay alternatives were fixed before testing. The following search for mixed delays is retrospective.

Allow each of the five joins between passive stations a delay of one or two groups. A choice is ordered by distance from the active buyer. All 32 choices fit at least one buyer's sequence. Sixteen fit every buyer sequence. **Four** fit all the partner dates as well. They all give the first three joins delay one. The last two remain free. This comparison pools layouts and assumes the same delay pattern measured from the buyer.

An alternative assigns each physical link a fixed delay in either direction within one layout. Reverse the order of the three middle links when reversing the buyer. On each bounded 202 layout the two directions select delay one on all three middle links. On Level 2 the B–W link still allows either delay. The new purchases below test the outer links.

## Move the buyers

Keep the native initial hands. Fund U, B, W with 120 extra units each on Y, and B, W, D on Z. Each outer funded station is a buyer along its outward arm. The middle station hears both and reads the date of the second passive station along each arm. Predict 32 replies per buyer and the corresponding dates. All 768 pairs agree.

Before these releases we predicted where changing only one delay to two would first change the partner's date. Each entry gives the payment ordinal and the predicted reading at delay one. In every case the alternative gives zero.

| Layout | U–P on Z | P–Q on Y | D–H on Y | H–J on Z |
|---|---|---|---|---|
| Level 2 | 4 gives 2 | 3 gives 1 | 4 gives 1 | 7 gives 2 |
| First 202 | 8 gives 3 | 3 gives 1 | 9 gives 3 | 9 gives 3 |
| Second 202 | 10 gives 3 | 7 gives 2 | 8 gives 2 | 5 gives 1 |

Test the shorter arm first. It fixes the last link without the penultimate one. The longer arm then tests the remaining link. This separates all four choices if a link keeps its response when the drive changes. It leaves continuous delays within one group, local handling and launch conventions unresolved. See also [the cleared turn test](../../turns/README.md) and [the two-clock comparison](../../../../../../openRSI/switch/transit/TWO.md).

## Replay

The [independent purchase test](../../../../loops/transfer/contrast/README.md) asks which changes of funding determine all the intake gaps at two readers under a fixed price per directed contact within a purchase.

Run **python -IBS read.py** here. The [reader](read.py) checks every prediction, the [period and individual date tests](DATES.md) and the [whole-sphere tests](ECHO.md). The [separate replay](replay.py) checks issues, receipts, priorities, funding, settlement and the two directions of every date registration.

The [books](books.json.gz) give layout index, priority reversal, hand setting and drive, followed by the hand offsets, door destinations, incoming order, eight words as hex, registrations and physical addresses. A registration lists both sites and the increments of the latest foreign receipt number seen by each. The uncompressed SHA-256 is fixed in the reader. Run **python -IB acquire.py** with the native dependencies for all 216 registrations in both service traversals. The archived trials are deterministic. Repeated settings, overlapping dates and copied runs do not constitute independent samples.
