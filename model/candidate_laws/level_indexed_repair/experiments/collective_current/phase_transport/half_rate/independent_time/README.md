# Two local clocks and one external return

At **65180** a bill alternates between **10 and 11 grants** at consecutive primary receipts. It returns to its starting price in **two external returns** if repeated local responses take the same time. The same comparison holds at **65266 and 64128**. Each has a second mark between primary receipts. The records fix its period under the same hypothesis. They leave its position in that period open.

These are free releases on the prepared four stripes of level-indexed repair v0.1. The final law remains open. Use the [previous opening](../spatial/README.md) with descending intake priority at rotation zero, on the bounded Level 202 patch and the complete Level 5 sphere. The two levels each supply their own unit. [Plan](PLAN.md) · [Pilot and fixed paths](ROUTES.md) · [Records](books.json.gz)

A [six-stripe preparation](TRANSFER.md) times both marks without a delay model at the readers. [Exterior probes](RIM.md) recover the total spendable work and test the phase with every circuit book hidden. [Four passive readers](PASSIVE.md) predict later work in the same release and compare two clock gaps under opposite intake orders.

## 2b · Timing without using the detector

Identify a payment by issuer, recipient and ordinal after release. Give its receipt a date in an effective description of the comparisons. Dates need only preserve the local orders and place each issue before its delivery. No service timestamps enter. For each passage used below, suppose the delay from a receipt to delivery of an immediate issue is positive and repeats at that station for the same incoming and outgoing contacts and the same complete intake and issue words. Individual receipts can have different dates. The proof uses no equality of delays at different stations. The price of this hypothesis is that sufficiently old history and remote conditions cannot change the response at fixed inputs.

Let X be payment **64130 → 64135**. The first X starts a return through the following payments.

    64130 → 64135 → 64130 → 64153 → 64130 → 64135

The first and last receipts define R at 64135. The same four responses take X number k to X number k+1 for k from 1 to 5. Thus each span equals R. Next use three [fixed paths](paths.py) from X number k to the primary receipts numbered k for k from 2 through 6. At each step add the measured passage's unknown delay going forward and subtract it going backward. For each path the signed list of delay terms repeats. Subtraction between consecutive paths cancels it. This gives R at all three readers from the second receipt onward.

For example, go backward from X number k to receipt k−1 from 65157 at 64130. Go forward to the kth payment back to 65157 and then the kth delivery from 65157 to 65180. Two other paths use nine signed comparisons each. The [clock reader](clock.py) uses the books of **13 stations outside all 21 circuit sites**. They include the payments those stations receive from the circuits. The experiment checks the other ends separately. This establishes a common rate under the hypothesis. The three unknown path sums can differ. Equal ordinal labels do not establish simultaneous events.

The paths and delay terms repeat across preparations. Allow the last two complete local turns to affect the response and start the return one cycle later. Primary receipts **3 through 6** still have spacing R. With four turns of memory use receipts 4 through 6. When the history is unrestricted this comparison alone gives no such period. The complete Level 5 control uses payments from **2020 to 2023**, with four primary receipts at each reader. Its returning path uses 1931 in place of 64153.

## 2a · Why the two controls matter

| Reader at Level 202 | Primary P | Secondary S | Companion |
|---|---|---|---|
| 65266 | 65173 | 65271 | 65277 |
| 65180 | 65157 | 65171 | 65183 |
| 64128 | 62721 | 64135 | 65153 |

Each mark reports whether the companion paid in that intake. In all **64** combinations of independent early launches the four repeating patterns, starting with P, are as follows.

| Local launch | Companion bits | Grants for twelve jobs after each full intake |
|---|---|---|
| Neither | 1010 | 10, 11, 10, 11 |
| First | 0011 | 11, 11, 10, 10 |
| Opposite | 1100 | 10, 10, 11, 11 |
| Both | 0101 | 11, 10, 11, 10 |

Write a and b for the bits at P and the following S. At each reader A, follow the four consecutive payments

    P → A → S → A → P → A.

The delay Xₐ to the S mark has two terms. Only A's first response depends on a. The delay Yᵦ from S to the next P mark also has two terms. Only A's response to S depends on b. The [reader](read.py) checks these signatures including the complete words. It uses no earlier memory for this step. On intervals already timed from outside,

    X₀ + Y₀ = X₁ + Y₁ = X₁ + Y₀ = X₀ + Y₁ = R.

The two single launches give only the first two sums. The controls supply the crossed pairs. Subtraction gives X₀ = X₁ and Y₀ = Y₁. So S also repeats every R. The verified response terms extend the result to the first primary interval and the last intervening mark. A full single-launch cycle lasts 2R on either clock. The crossed comparison requires the response terms to transfer between releases.

**How the bills were checked.** The preparation supplies two units at each reader before the early payments. Add receipts and subtract issues. With other stations receiving only, the next twelve jobs cost thirteen minus the units on hand at these cuts. Across two enumeration orders per level, **4,608** Level 202 and **3,072** Level 5 closed intakes gave the table. These include previous settings and correlated repeats. On Level 202 the clock payment always came last. On Level 5 a later companion intervened at **512** marks. Those prices apply at intake closure.

On fresh Level 202 copies buy the jobs at all twelve marks per reader on first/first/first and opposite/first/opposite. The two collars give **144 purchases**. Each of the 144 controls receiving one extra grant paid one grant less. These are work costs on copies. The original measurements continue freely to settlement. The table covers only the enrolled window.

## What remains free

[Three assignments of dates](calendars.py) preserve the local books and paired issue order. Set R to 48 for the calculation. External passage delays are 12 plus the destination intake priority index minus the starting index. At each reader put the S mark 16 or 24 after P. Date the payment to S ten before that mark. Date the payment to P before the next primary receipt according to P's intake priority. Both assignments satisfy the same passage equalities and every enrolled precedence constraint. Thus **one third and one half** remain possible, a distinction that matters for the [frequency ambiguity](../subclock/README.md).

In a third assignment use 24 after a zero primary bit and 16 after a one. This needs only the primary bit in memory at A's response to S. It leaves all primary dates unchanged while successive S gaps alternate between 40 and 56 on a single launch. On the two single launches alone even this assignment needs no memory because a equals b. The comparison establishes neither universal proper time nor a rest energy. A periodic detector on a funded background can give this bill without a free massive particle.

Run `python -IBS read.py` here. With the native dependencies run `python -IB acquire.py` for the 256 releases and the purchase controls. The SHA-256 of the decompressed [archive](books.json.gz) is `b3784a219ec5d289242a8d5f5db5165a320ba6ec05efb08562033a257c8adc1a`.
