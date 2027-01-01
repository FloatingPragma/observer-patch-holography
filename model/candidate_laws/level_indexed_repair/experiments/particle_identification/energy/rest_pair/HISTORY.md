# What if an earlier payment changes the next grant's price?

**2a and 2b · OW-02 · [Two captures at rest](README.md).** On the same Level 202 apparatus, the laboratory now sends both probes **before** buying missing flights from S. W’s first success requires two more grants at S on the blank, one on B alone and none on the pair. This test changes the order recorded at the traps. All the successful minima agree on every final issue and receipt count, including the two traps' clocks.

One comparison also limits how the work value of a grant can depend on the supplier's earlier signed book. It uses a single supplier S for both captures. Two **separate** purchases before the first issue give the same signed payments as two purchases separated by that issue. If prices of single purchases depend only on the supplier and its earlier signed payments, and the terminal account excludes a separate price for admission dates, the two single grants must have the same price. The experiment leaves batch pricing free.

[New books](history.json.gz) · [Reader and native replay](history.py) · [Earlier S bids](shared.json.gz) · [Two-donor comparisons](paid.json.gz) and [controls](balance.json.gz)

## W's test

Keep the original opening of the shared-supply experiment. S (32676982) first pays a six-contact route to B (32674330), then an eight-contact route to A (32676894). Let the laboratory admit nothing, one unit, two singly with clearance between them, or two together. At rest, each loaded trap records a receipt without a payment. Opening the two local probe donors now sends their payments into A and B. A vacant trap retains this input. An occupied trap sends a payment down its arm towards M (32674307).

On copies with those same probes, buy zero, one or two more grants at S, one at a time. Close with one payment from K. W (32674310) reports success if M pays it before K does. On a miss W hears K first. On success W pays 32674305, who signs the other end. W sees no capture count or S book. The laboratory takes the first successful bid in this fixed menu.

| At rest | W succeeds on bids | Total new grants including probes and closing | Traps receiving probe before flight at the minimum |
|---|---|---:|---|
| Blank | 2 | 5 | A and B |
| B | 1, 2 | 4 | A |
| A and B, serial | 0, 1, 2 | 3 | Neither |
| A and B, together | 0, 1, 2 | 3 | Neither |

On the diverted opening the last left guide pays 32676871 instead of M. **All twelve bids fail** in each priority. Thus counting admissions to S is insufficient to establish that W can do the job. Matching the terminal holdings also excludes a cheaper completion by [inventory balance](RestWork.lean) because the successes lose no payments.

## Which records match?

At each minimum the five grants from opening through closing go to the same places. S buys two. Both probe donors and K buy one each. Their local payment books are empty at their one purchase. S has made one issue before its second serial purchase, including on the blank. The earlier control bought the missing flights *before* probing. Compare every new winning run to that control's blank at its winning bid, using the same priority.

* All holdings, next doors, directed counts, credit and debit clocks, registration fields and next service lanes agree. No payment reaches the boundary.
* The ordered signed books differ at exactly the traps in the last column. On descending priority M also differs when either trap is in that column. On ascending priority M always agrees. Every other book agrees in both comparisons.
* With the two grants together or serially before probing, even the ordered books agree. Their admission dates at S are respectively **(0,0)** and **(0,1)**, measured in earlier local payments. The laboratory can tell them apart.

A matching end concerns future service and the indicated records. It does not rewind a capture. Once an ordinary grant or receipt fills an empty trap, further unassisted issues leave at least one there. Ordinary grants cannot return that trap to its empty preparation on the same copy. These comparisons use separately prepared copies.

## What the matched invoices force

Consider an energy account conserved through ordinary transfers on this lossless experiment. A single grant adds a price determined by the supplier and its earlier local book. Allow different prices at different suppliers. Let $g_0$ be the first S price and $g_1$ its price after the first grant and S's first issue. Let $F$ be the cost of the two probes and K. The locations and local prefixes used in $F$ agree in all four trials.

### Two separate purchases at one date

Reserve two grants at S. [Admit one with zero service visits](../../../../SPEC.md), then admit the second and resume. The native reader checks that S gains one unit at the pause, one remains in reserve and no payment book advances. Compare the S journal with the cleared serial purchases and with the single batch.

| Purchases | At version 0 | At version 1 | W hears |
|---|---|---|---|
| Two singles, paused | 1 then 1 | None | M then K |
| Two singles, cleared | 1 | 1 | M then K |
| Batch | 2 | None | M then K |

In each case both purchases precede probing. Every ordered issue and receipt book agrees, as do cumulative admissions by site and the final working apparatus. Apply the same terminal value on these records. A separate price for the version or grouping of admissions would violate this premise. The paused singles both see the empty signed prefix, even though S holds more stock at the second purchase. Comparing just the two rows of singles gives
$$
 g_0+g_0+F=g_0+g_1+F .
$$
Therefore $g_1=g_0$. In fact this step needs only that the common completion preserve differences and that distinct prices at a fixed value produce distinct updated values. The [Lean implication](RestHistory.lean) proves this cancellation and the following additive consequence, the latter for integer subdivisions of a common unit. It takes the matched accounts as hypotheses. The replay checks the records. No price for a batch enters the argument.

### The resting increments

Now use the serial arms alone. Each includes the same admissions at the same local dates and with the same supplier prefixes, even though the probes change position. Their total increments from opening are identical. Conservation forces a common terminal value $T$ even for a history account pricing the different orders at A, B and M. At the rest cuts the three apparatus values satisfy
$$
 E_{\varnothing}+F+g_0+g_1
 = E_B+F+g_1
 = E_{AB}+F=T .
$$
Hence the first and second resting increments are $g_0$ and $g_1$. Under the single-grant and terminal assumptions the pair supplies twice B's increment. The [original calibration](README.md) anchors A at 511 keV. Using that same common work supply gives 1,022 keV on the pair. The comparison here alone leaves the exchange rate between S and a different supplier open. It also leaves open how much of a total apparatus value belongs to a trap rather than its guide, and its relation to inertia.

For comparison the earlier **two-donor** tests allow independent A and B flights. Pay the missing original donors after probing or before probing. In all eight winning protocols each of the five suppliers buys once at its own empty book. In the early protocols even the final ordered books agree. In the late protocols only the traps and sometimes M differ. Under the same local price and conservation assumptions those histories still have equal total value. The independent preparation increments are $g_A,g_B,g_A+g_B$ for arbitrary first donor prices. This proves separated additivity in that account, but cannot force $g_A=g_B$.

## Two controls on the pricing assumptions

Start from unit work and add one extra unit of value for each S admission made after its first issue. This term is unchanged by payments. Two paused singles cost two. A batch at version zero still costs two. The serial purchase costs three, and the admission dates tell the difference. Alternatively charge one extra unit for every S grant beyond the first, even within a batch. The serial, paused and batch prices now all equal three. The two paused grants have identical signed prefixes but different prices, violating the single-grant premise. The second unit costs two. All the payment books and all W outcomes remain the same. No physical price for either extra term is established here.

Run `lean +leanprover/lean4:v4.29.1 RestHistory.lean` for the two implications, `python3 -IBS history.py` to replay the records and `python3 -IB history.py --native` for the new acquisitions on collars three and five, both priorities and both traversals. The archive stores each distinct setting by priority once. The native replay repeats the earlier blank reference with both S grants before probing. The other comparisons of earlier records use their original books.
