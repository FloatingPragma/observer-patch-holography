# Two passive returns after one launch

**2a and 2b · OW-26 and OW-27.** A single stored job at 4230 changes the first marked arrival at observer 4025 from **turn 9 through 4228** to **turn 10 through 4224**. A second mark in the same trial comes **one turn earlier** through the opposite contact. No relay receives a grant after launch. The signed books show where the order changes. A physical deflection or an extra distance would require a separate comparison.

[Forecast](TWIN_RETURN_PLAN.md) · [Native acquisition](acquire_twin_return.py) · [Words](twin_return.json.bz2) · [Replay](twin_return.py) · [Longer run](LISTENER.md)

## Which return will 4025 record?

Use the bounded Level 202 preparation 1477 at placement 474962. Begin with the [pilot opening](PILOT_REPORT.md), low and twenty common units. The laboratory fills any subset of 59 remaining vacancies with one unit each. This makes no payment. Only K = 4025 receives 48 units at launch. Keep the first 16 complete turns and their replies. This is a finite prefix.

K counts a turn each time it pays once through each of its three doors. At the first receipt of a mark, record the turns completed and **every** payer carrying that mark in the intake before the next issue. The payers independently date their departures. Each of the three starts with one unit and receives exactly one pilot payment from K per intake. It pays out the excess before the next intake. Count those intakes locally. No comparison uses a scheduler step as elapsed time.

Write L for 4224, R for 4228 and LR for both. The only relevant vacancies for this table are A = 4230, B = 4646 and C = 4650. Neither marker site has made or received any payment before launch.

| Added at these seats | Mark of 5084 | Mark of 5088 |
|---|---:|---:|
| None | 9 R | 15 L |
| A alone | 10 L | 14 R |
| C or AC | 10 LR | 14 R |
| B alone | 11 LR | 11 LR |
| AB, BC or ABC | 11 L | 11 L |

**Read the inputs before either marker.** At R, use the intake containing pilot six to read B by a payment from 4437. At pilot seven read A by a payment from 4027. If B is absent read C there by a payment from 4437. Otherwise C is present exactly when the fifth new receipt at 4437 comes from 4650. Use the first issue closing R's seventh intake. These prefixes contain neither mark. The replay matches each issue to the receipt of the same ordinal on that directed contact and preserves local order. The two prefixes precede the first issue by K on the return turn and each marked departure producing a first hit.

This is a prediction from **distributed** records. K alone has the same first 38 postings on blank and C, with 27 issues and 11 receipts. Its next payment from R differs only in the 5084 bit. The distributed answer need not have reached K. [How many books are needed?](TWO_BOOKS.md)

## Why all 2⁵⁹ choices are covered

After any due visit a worker's cumulative issues equal the smaller of its previous issues plus three and its available total above reserve. The latter is opening stock including fixed grants plus prior incoming payments less one, floored at zero. With the opening door fixed, a longer list of issues contains the shorter list at every door. Induction over service visits therefore makes the full loading an upper bound on cumulative traffic through every door at each cut. This argument bounds first contact. It does **not** assert monotonicity of marker dates.

Filling a vacancy can cause no issue until it receives something. In the fully loaded comparison the only vacancies able to receive on visit $t$ and reach K in another $d$ contacts by visit 30 are as follows. The visits count dependencies only.

| Seat | A | 4232 | 4640 | B | C | 4652 |
|---|---:|---:|---:|---:|---:|---:|
| Earliest intake $t$ | 5 | 13 | 19 | 7 | 11 | 19 |
| Fewest contacts $d$ | 3 | 5 | 5 | 3 | 3 | 5 |

Through visit 32 the only other vacancy reached is 4654 at visit 31, seven contacts from K. At most its issues and their immediate receipts can change by the cut. Thus it cannot change the reported comparisons. The replay checks **all 64** choices on the six seats. Even the three additional seats in this table never change the forecast.

Per priority there are also eight trials loading the other 53 together, eight with 60 launch units, eight with 5088 muted, and eight each with placement 315 active and muted to isolate 5084. The payments agree on matched trials after erasing marker bits. Muting removes the corresponding hit. Both traversal orders give identical words for each of the 208 exposures across the two priorities. The plan preceded native acquisition and followed an exploratory search. The apparatus was selected for a contrast.

## Which issue was seen?

A marker can be copied on every payment. At a receipt, take the union of the possible last departures from the original marker site along its copying paths. At the site itself restart this set on each issue. For each packet producing the table's first hits, 5088 requires its first issue to 4865. The same holds at 5084 when B is empty. With B filled each first packet allows both postings 2 and 4 at 5084, to 4865 and 4861. A shared bit alone [can leave the emission ambiguous](PASSIVE_ORIGIN.md).

For blank, A, C and AC we can do better. Intersect the necessary issues over all incoming copies and the retained copy, adding each fresh issue to its outgoing packet. **Every detection below requires the same pair of departures within that trial** from 4865 to 4646, its local postings 2 and 8, respectively. These are the first issues through that door carrying the respective marks. This check includes both payers in a tie and the late receipt at 18 in the clock team's [extension](LISTENER.md). The extension reproduces the earlier words through turn 16. The 48-unit trial alone only gives a lower bound beyond 16 for that last arrival if it occurs.

| Loading | K, either incoming side | L from 4433 | R from 4437 | R from K |
|---|---|---|---|---|
| None | 9, 15 | 10, 14 | 9, 18 | 10, 16 |
| A | 10, 14 | 10, 14 | 11, 14 | 11, 15 |
| C or AC | 10, 14 | 9, 14 | 10, 14 | 11, 15 |

**Check a competing route.** Compare blank and A. The first departure from 5084 follows the same receipt from 4861. At 4437 the second payment toward R moves from after to before its first marked receipt from 4646. R's outside detection moves from 9 to 11 while L stays at 10. K receives its first copy at its own receipt 12 on blank and 14 on A (13 on A under reverse priority).

In both trials the earlier listener sends a copy to K. K sends it to the other listener in the very intake containing the later outside receipt. The outside payer's issue does not descend from K's detection in the recorded order. Under ordinary priority the copy via K arrives **one receipt before** the outside packet on blank and **two before** on A. Reversing priority puts it that many receipts later. Thus with strict elapsed time per successive receipt and causal payments the selected outside detections on ordinary priority cannot both be the earliest possible arrivals of one emission. Treating an intake as a tie loses that strict test. Neither case assigns an angle to a contact.

The first **outgoing** marked payments at the two listeners keep their causal order under either priority. On blank R at posting 24 precedes L at 26. With A alone L at 26 precedes R at 32. The replay checks a chain through K in each direction.

## A timing difference on R's own book

On blank take both arrivals from 4437 and both from K. On the [extended record](LISTENER.md) R sees, in order, **4437 first, K first, K second, 4437 second**. The interval on the outside contact exceeds the interval via K by the sum of two local gaps. Each contains a matched round trip.

| R's postings | First gap | Second gap |
|---|---|---|
| Ordinary priority | 23 to 27, one receipt step | 47 to 52, three receipt steps |
| Reversed priority | 21 to 27, three receipt steps | 47 to 51, two receipt steps |
| R sends within the gap | 25 to K | 50 to 4437 |
| Other observer receives then sends | K at 39 then 40 | 4437 at 25 or 26 then 27 |

K has only R's copy when it sends back. In the second gap 4437 **already received** the mark from 4646 at posting 23. Its return follows the exchange with R but its label need not come from R. The excess on R is positive for any strictly increasing dates on these receipts, with no conversion between observers. Calling the excess propagation time alone would discard the recorded handling. There is no requirement that the two excesses under different priorities be equal.

## Can the two jobs act only through a change of velocity?

Apply the [coast comparison](COAST_RATIO.md) to the two departures from 4865. Suppose their separation tracks a coasting body, with fixed viewing directions, constant path delays within each trial and transferable clock conversions. Allow the emission interval to change freely. For two chosen readings let $g_s$ be their interval ratio at loading $s$. The first and second projected momenta $U_s,V_s$ include fixed positive gains, so $g_s=U_s/V_s$. Add independent increments for A and C, each allowed a different value. Then $U_{AC}=U_A+U_C-U_0$, and likewise for V. Whenever $g_{AC}=g_C$ this requires

$$
(g_A-g_C)V_A=(g_0-g_C)V_0.
$$

* **K and R from 4437.** On any one strictly increasing conversion of the pilot numbers, with separate constant gains divided out, $g_0<1$, $g_A>1$, $g_C=g_{AC}=1$. The intervals are nested. The identity fails even for signed increments because both total projections must be positive.
* **L and R from outside.** On separate affine scales the ratios up to a constant are $4/9$, $4/3$, $5/4$, $5/4$. The same contradiction holds. Allow separate increasing calendars. Then $g_0<g_A$ by containment. With nonnegative job projections, $g_C$ would have to exceed $g_A$. This needs the interval from 9 to 10 as a fraction of 10 to 14 at L to exceed the interval from 10 to 11 as a fraction of 11 to 14 at R. If the longest pilot interval divided by the shortest at each listener is at most $H$, this requires $H/4>1/(3H)$. The [independent job price bound](COAST_BOUND.md) requires a factor above 2,368 at R under additional conservation premises.
* **R alone.** Divide its interval from K by its interval from 4437. Under any fixed strictly increasing calendar on its pilot counts, $g_0<1<g_A$ and $g_C=g_{AC}<g_A$. This fails even if the two routes are allowed different fixed projections, provided A has nonnegative second projection. Indeed the identity gives $(g_A-g_0)V_0+(g_A-g_C)(V_A-V_0)=0$.

These are tests of specific clock and propagation assumptions, developed after inspecting the returns. Within-intake offsets, changing delays or a different moving source can invalidate them. The local contacts demonstrate handling changes. Neither the inferred mass of a freely moving body nor the size of a gravitational signal has been measured. OW-26 still needs independent inertia, release and range comparisons and unfitted strength. OW-27 needs a clock or delay and a bent bearing from the same calibrated source.

Run `python3 -IBS twin_return.py` here. With the model dependencies `python3 -IB acquire_twin_return.py` repeats both native traversals against the archived words.
