# Six local reports separate flight from handling

**2a and 2b · bounded Level 202 · seed 1477 · q97.** On the [two trials at 233](../LAUNCH.md), an uninterrupted three-level clock requires a directional difference around the [six-contact relay](../relay/README.md) on B. **Every one of the 71 payments on those six links can have the same flight duration in both directions.** This holds at both minimum clock spans. Handling can account for the entire difference.

Across the full network the conclusion changes. If the delay between intake closes repeats on each directed contact, at least **54 of 560 directed contacts** must have variable flight time in a comparison sharing the calibration across A and B. With a common flight time in both directions on each retained link, at least **35 of 313 links** need an exception.

[Preparation](../../CLOCK.md#what-was-measured) · [Which payments enter the close comparison](../EDGE.md) · [Replay](check.py) · [Clock examples](ring.csv) · [Flight examples](lags.csv)

## What two observers can measure

Keep the moved purchases after 18's credit 57. Compare ordinary and reversed receiving priority at 27. Match each issue and receipt by ordinal on that directed contact. Preserve strict local order and require each payment to arrive after issue.

For a payment from $u$ to $v$ in the first service after an intake, let $d_{uv}$ be the duration from the sending intake close to the receiving intake close. Assume a fixed positive value for each direction over the trials specified. Use the [expanded comparison](../EDGE.md#how-much-can-the-newly-occupied-readers-tell-110), including the newly occupied readers after their first receipt. Write
$$
d_{uv}=b+f+c.
$$
Here $b$ is the sender's wait from close to issue, $f$ is flight from issue to matched receipt, and $c$ is the receiver's wait from that receipt to the end of the intake. The records give $b>0$ and $c\ge0$, with $c=0$ exactly for the last receipt. A flight is defined on every matched payment, including those outside the close comparison.

We ask which assignments of times to the entries satisfy these comparisons. Local scales for the same duration are constant and positive. All physical duration readings below are proposed. No queue position or service number supplies elapsed time.

## A test on six clocks without synchronizing their origins

Use the outward direction $112\to149\to190\to227\to180\to141\to112$. On each of its twelve directions select the **first** matched payment after the cut. At observer $u$ let $a$ and $b$ be its predecessor and successor in this list. Write $I_v$ for the local date of receiving the selected payment from $v$ and $O_v$ for the local date of issuing the selected payment to $v$. Report

$$
D_u=\frac{(I_a-I_b)+(O_a-O_b)}{R_u}.
$$

Here $R_u$ is a local duration giving one reference round. Use the following intake closes, numbered by lifetime receipts. The replay proves each equality to $R=d_{0,5}+d_{5,0}$ in comparable units by integer elimination on the payment paths.

| $u$ | 112 | 149 | 190 | 227 | 180 | 141 |
|---|---|---|---|---|---|---|
| $R_u$ | $[20,21]$ | $[14,15]/2$ | $[8,9]$ | $[5,6]$ | $[8,9]$ | $[17,18]$ |

Summing the six reports pairs each outward arrival with its issue and subtracts the reverse flights. The origins cancel at each reader. The result is the directional difference of **flight alone**, in rounds. This identity holds for the selected flights without requiring equal flight times on later payments. For a check on repetition, each direction has at least three payments. With fixed flight, the interval between any pair of issues must equal the corresponding arrival interval in rounds. Compare the first two, then reserve the third for a test.

**Why all six matter.** In each strict example below, choose any of the six observers. Move just its issues to the next observer earlier or later by half a date unit. All local gaps and flights originally have at least one unit. Every receipt date in the network, all other observers' issue dates, all intake delays and both clock readings survive. Even flight repetition in each direction survives. The sum of reports changes from zero to either sign. Thus the five other observers and all receipt dates together cannot determine the sign when directional flights are allowed.

## The clock control

For these examples use separate intake delays per purchase. Keep every order and every matched payment, and set all flights on the six links to $R/64$. The [two returns](../relay/README.md) at 227 give the circulation of delay **including handling** on B. The test above gives zero in the same assignments.

| Minimum frequency span at 233 | Reading at 227 on B | Total circulation on B in rounds | Flight circulation |
|---|---|---|---|
| $7/15$ | $9/7$ | $2/7$ | 0 |
| $13/15$ with 110's ratio two on A | $21/13$ | $8/13$ | 0 |

The [middle-stop control](../LAUNCH.md#why-the-middle-stop-matters) on A fits that same flight duration too. Thus even perfect timing between intake closes leaves a directional travel effect undetermined. Using it as evidence of gravitational rotation would require independent handling and geometric calibrations.

## How many flights can repeat across the network?

Count a directed contact once, regardless of its number of payments. In the last column count an undirected link once and require one flight duration for all its payments in either direction. The first and second counts optimize separately. An exception allows arbitrary positive flights on that contact or link.

| Scope of the calibration | Minimum exceptions among 560 directed contacts | Minimum exceptions among 313 links |
|---|---:|---:|
| A | 43 | 27 |
| B | 47 | 28 |
| A and B, same exception list, separate prices | 53 | 34 |
| A and B, same exception list and prices | 54 | 35 |

Every row uses both priorities together. Prices here include each $d_{uv}$ and the flight times required to repeat. This table optimizes over all assignments of those prices. It imposes no autonomous clock. The [fixed travel examples](../../../../FIXED_LEGS.md) leave the delays between intake closes free.

### A lower bound from order alone

Consider two payments after the same sending close, first to $a$ and then to $b$. Suppose the first arrival ends its intake. If both flights repeat, put $p_{uv}=d_{uv}-f_{uv}$. Then

$$
p_{ua}=b_a < b_b \le b_b+c_b=p_{ub}.
$$

Here $b_a,b_b$ denote the two sender waits. One sender can give the opposite comparison later. On moved A, observer 0 pays 3 before 7 after credit 152 and 7 before 3 after credit 178. Both times the first delivery ends its intake. At least one of those two flights has to change. On B the same conflict occurs after credits 168 and 150.

For each sender collect all such inequalities. There are at most three destinations. A cycle of two or three strict inequalities therefore gives a list of contacts of which at least one must be an exception. For shared prices collect the inequalities before finding cycles. For separate prices find cycles separately and require a common list hitting all those cycles. For the reciprocal column drop the direction when listing the possible exceptions to a cycle.

The [replay](check.py) drops redundant supersets and computes the least number of exceptions meeting all remaining cycles. Choose an unmet cycle, try each of its contacts, remove all cycles that contact meets, and take one plus the smallest remaining cost. The empty family has cost zero. A contact can be skipped whenever another covers every remaining cycle it covers. This lower bound uses neither a measured separation between issues nor an assumption about a minimum flight.

### Attainment and resolution

For each row and column independently, use a delay of 100,000 per retained close comparison. Use flight $99{,}900-4n$ on each fixed contact or link, with $n$ from [the table of lags](lags.csv). Missing entries have $n=0$ and $-1$ denotes an exception. The split rows use the two indicated sets of lags with one exception list. The replay assigns dates to all entries and verifies the actual set of contacts or links that vary. For each priority there are 4,944 matched flights and 4,846 close comparisons on A, and 4,898 flights and 4,801 comparisons on B. All the lower bounds are attained.

For a resolution control, assign every flight and every close comparison duration one and allow ties in the local orders. The replay verifies these weak assignments. Rescale them to the same round as a strict assignment and mix in an arbitrarily small positive fraction of the strict assignment. The orders are now strict and every required change in flight can be made arbitrarily small relative to a round. The exception count alone gives no positive lower bound on the relative size of the changes.

## Reproduce the comparisons

Run `python3 -IBS check.py` here. The input archives are checked by digest. Linear and integer optimization helped find the certificates. Verification uses the standard library. For each table the replay follows the equality edges to express each date as a component origin plus an offset. It raises origins to meet the ordering inequalities and checks every equality and inequality on the final dates.

In [ring.csv](ring.csv), divide the middle, $z$ and $s$ columns by the divisor to recover the prescribed $K,z,s$ of the [clock test](../LAUNCH.md). Ignore $s$ on A. The default directed delay is the unit column, the round is twice that unit and a flight on the loop is one thirty-second of the unit. These certificates and the exception table answer different questions. The six-link examples keep both clock predictions available. The network counts minimize variable flights without those predictions.
