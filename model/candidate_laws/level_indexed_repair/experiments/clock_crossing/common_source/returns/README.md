# Which intervals do other observers recover when a payer falls silent?

**Level-indexed repair v0.1 · Complete Levels 0 and 1 · 1, 2a and 2b.** The final law remains open. On opening 63450 two observers can each show that one of their gaps contains two of the other's. At least one reader must have a longest gap more than twice its shortest in any common dating. The [two-book proof](NESTING.md) gives a complete test for arbitrary proposed bounds on each gap. It needs no steady payer or fixed travel time.

On opening 63445 observer 3 reads exactly the same four payment bytes twice. On the first occasion 6 replies directly. On the second occasion 6 also exchanges payments with 21 before the reply. The other books distinguish the intervals. Here we test what the whole network can reconstruct by pairing payments.

The [return test](PLAN.md) precedes the releases. The [mark test](MARK_PLAN.md) selected its paths after the releases and before collecting the monitor reports. The [work comparison](RULER.md) includes the wrong prediction for one link and a test at individual receipts.

## 1 · Grouping the payments

Use [the service rule](../../../../SPEC.md) on uncut spheres at placement 1. Each working station has one resident. Each even station gets one, two or three extra units once. No one receives another grant before settlement. Each station number names a home and lane in the archived address list. At Level 0, 3 is lane 1 of home 1, 6 is lane 0 of home 3 and 21 is lane 1 of home 10.

A credit counts a receipt. A **group** is a maximal run of receipts. The last receipt names the close. A station's own issues divide the groups. The first issues at an even station have no preceding group. We omit these launches from timing comparisons.

The launch empties every surplus. Subsequently at most three different neighbours can pay a station before its next opportunity to issue. At that opportunity it issues exactly as many units as arrived. Induction therefore gives one group for each nonempty intake. An empty intake leaves no entry. The count of groups alone loses those gaps.

Use both books to match an issue to a receipt by payer, recipient and ordinal on that contact. Check the five carried bits. For each match after launch, draw an arrow from the payer's preceding close to the payee's receiving close. Every arrow crosses one service step in the construction. Consequently a path between two closes gives the same signed count on every route, adding one forward and subtracting one backward. This proof uses the service rule. The calculation reads no service index.

## 2a · Seal one receiver at a time

Remove every arrow touching the receiver. Keep the offers in the other books, including their recipients, ordinals and masks. For each pair of offers from different payers, compare the two sending closes. If no path connects them, abstain. Otherwise the signed count predicts which group comes first. Zero predicts one group, ordered at the receiver by its declared intake priority. Both offers cross one further step, which proves this rule. This is reconstruction from settled books. A payer may already know something from an earlier reply. We do not claim a forecast from a common past cut.

| Seed | Level | Extra | Groups | Arrows | Pairs decided / possible | Same group | Rank / bound | Directions with immediate return |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 63445 | 0 | 3 | 1,004 | 1,502 | 15,706 / 19,915 | 597 | 70 / 70 | 108 |
| 63446 | 0 | 3 | 1,029 | 1,527 | 16,031 / 20,720 | 603 | 70 / 70 | 108 |
| 63447 | 0 | 1 | 447 | 485 | 922 / 2,098 | 39 | 39 / 70 | 69 |
| 63448 | 0 | 2 | 738 | 974 | 6,454 / 8,340 | 257 | 70 / 70 | 101 |
| 63449 | 1 | 3 | 24,993 | 38,469 | 2,584,416 / 3,200,773 | 16,336 | 310 / 310 | 468 |
| 63450 | 1 | 1 | 10,960 | 12,358 | 208,659 / 329,938 | 1,208 | 308 / 310 | 437 |

All 2,832,188 decisions agreed with the sealed books. The other 749,596 pairs remain unscored. On 63445, 3 alone gave 639 of 703 decisions, including 26 in one group. At 21 the counts were 306 of 376 and 9. On 63449 the corresponding figures were 18,863 of 27,647 and 125 at 3, then 21,304 of 24,653 and 124 at 21. The verifier prints both receivers on every opening.

Reversing intake priority preserved the matches, masks and group membership. Keeping the old priority would reverse all 19,040 decided comparisons within a group. The table counts each ordinary preparation once. The comparisons share many payments. These are exact checks on the archived words, with no sampling error estimate for other openings.

## 2b · What a stationary signal would fix

Assume a positive delay $D_{uv}$ for each directed working contact, fixed within one opening. Assign real dates to the closes, requiring $t_b-t_a=D_{uv}$ on every arrow from a close at $u$ to one at $v$. This assumes comparable units and no varying wait between the nominated events. We leave the rates of local credit counters unspecified.

Write $h$ for the signed counts from one root. The full graph of closes is connected on each opening. The contact graph has both directions on every working link. With $N$ stations and $M$ directed contacts, every choice

$$
D_{uv}=\lambda+q_v-q_u,\qquad t_a=\lambda h_a+q_u+\tau
$$

satisfies the equations. Restrict to positive delays. A return has duration $2\lambda$. As linear variations of $D$, the potentials supply $N-1$ independent directions by connectivity. The scale adds one more because its sum on a return is nonzero.

Take a spanning tree of the closes. A proposed list of delays fixes all dates up to the root date along this tree. Every other edge requires the signed sum round its closed walk to vanish. These equations suffice since every edge is then satisfied. Their rank is at most $M-N$, with $(N,M)=(38,108)$ or $(158,468)$. [Integer elimination](system.py) reaches the bound on four openings. There the displayed family exhausts the solutions. Every interval at one station is fixed in return units. The two sparse preparations leave 31 and 2 extra independent directions in the delays. Small perturbations of the all-ones solution retain positivity and the strict local order because there are only finitely many inequalities. The verifier checks the local order separately.

### Two identical local words

Write $u[c]$ for the close at station $u$ on credit $c$. On 63445 the inclusive bytes at 3 are `fd fa f8 fc` on both intervals. The initial group has payers 0 and 12 and the final one has payer 6 in both cases.

    3[29] → 6[25] → 3[30]
    3[38] → 6[33] → 21[29] → 6[34] → 3[39]

The two books of 3 and 6 alone show where the return differs. Subtract the first interval from the second. The difference equals the gap from 33 to 34 at 6 plus the change in the sum of the two contact delays. If that sum has not decreased, the second interval is strictly longer. This weaker premise needs neither one-way constancy nor a date from 21. A fixed price for that local word cannot date both on this premise. At full rank the ratio is two. Removing 3 still leaves paths between the terminal payers of length 6 and 16 with signed counts 2 and 4.

Without a timing premise even equality is possible. Keep the signed height as a date through $3[30]$. Continue from there with positive slope $a$. Every local and paired order survives. The two durations are now 2 and $4a$. Thus their ratio can be any positive number. These are alternative descriptions of one set of records. The construction uses no physical change of clock rate.

On 63446 the word `fc f8 fb` at 35 encloses paths of 2 and 100 steps on credits 23–24 and 26–27. The ratio under the stationary premise is 50. The longer comparison loses its connecting path when 35 is removed. Agreement in the whole network need not be recoverable by the other observers alone.

We checked delivery by registering two readers at a time on fresh replicas. At 6, credits 25 and 33 report 29 and 38 from 3. At 3, credits 30 and 39 report 25 and 34 from 6. The separate 6 and 21 registration confirms both middle marks. Across all five registrations the latest foreign credits from the native readers agreed with all 352 entries predicted from the payment dependencies. Each replica reproduced every payment byte at the original addresses. A monitor reports the latest mark it knows. Its value alone does not identify a unique path.

### Where a local clock fails

On 63445, $3[18]$ ends with payer 12 and $3[19]$ with payer 0. The return through $0[18]$ takes one return unit. The [positive slot prices](../PHASE.md) give $1-\phi(2)<1$ between those two individual receipts. Even equal endpoint slots cannot fix the problem on 63448. The path

    3[15] → 12[14] → 15[17] → 12[15] → 3[17]

takes two return units. The sequence of payers from credit 15 through 17 is 12, 0, 12. Its slot prices sum to one for every allowed phase. These examples separate dating the individual receipts from dating group closes. A physical instrument might use a different event, remember more of its history or compare another book. The signed count can recover the cadence of this service. Its conversion to proper time is open.

## Reproduction

Run here with assertions enabled. All three readers use the Python standard library.

```sh
python3 -IBS verify.py
python3 -IBS arrivals.py
python3 -IBS nested.py
```

With the [native law environment](../../../../README.md), run `python3 -IB` on [release.py](release.py), [cycle.py](cycle.py), [mount.py](mount.py) and [priority.py](priority.py) in that order. Also run `python3 -IB mount.py --nested`. Each checks both work orders and exact agreement with the saved canonical JSON. [books.py](books.py) pins all five SHA-256 digests of the decompressed bytes. The archives include the opening specifications, addresses and run fingerprints or identify their parent opening. The [tests](../../../../test_balanced_returns.py) include a separate rational calculation of both cycles, deletion of entire books before indexing and altered readings.
