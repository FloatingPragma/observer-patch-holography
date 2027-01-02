# Can the two senders time their launches on one purchase?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** On 96 purchases, observers 54 and 112 can compare two intervals without borrowing prices from another purchase. Under the delay assumptions below, the intervals agree on **96 of 96** and the forecast ratio at 54 follows on **95 of 96**. If the first payment after funding can have its own additional delay, that delay changes the sender comparison one for one. The records alone leave that change free. Proper time, the conversion to physical units and the final law remain open.

[Plan](LAUNCH_PLAN.md) · [Earlier purchases](CHAINS.md) · [Native runs](launch_native.py) · [Exact comparison](launch.py)

The [four-observer test](PULSE.md) checks repeated costs at the funded station, then withholds the replies to 149 and tests whether local counters can predict them.

## What is actually recorded?

Use ordinary priority on the [48 earlier matches](PEER.md). An intake closes at the last of a group of consecutive receipts. Brackets give lifetime receipt numbers. The launch is the close before a payment, with up to the first three issues counted as first service. All comparisons use the settled signed entries and their matches. The funding and the registration of reports from 112 at 81 are supplied apparatus.

Give two units at 233[5] as before. In separate purchases add 32 at 149[20] or at 186[14], on the marked receipt before service. We developed this choice on opening A with buyers 46 and 71. The [prediction](LAUNCH_PLAN.md#second-test-after-the-two-payments-from-112) covered 47 further preparations at each site. These are related interventions on the same opening families. The counts measure exact coverage of a finite menu.

| Sender | First launch | Second launch | Sole payer at both | Interval |
|---|---|---|---|---|
| 54 | 55 | 79 | 75 | $T$ |
| 112 | 22 | 37 | 149 | $L$ |

Observer 81 receives 54 then 112 at closes 34 and 51. The reports about 112 read 22 and 37. The early interval $E$ at 54 runs from 55 to 63, where the payer is again 75. All 96 purchases retain these endpoints, ordered intakes and reports. The earlier control supplies a forecast $n$ between 33 and 36 for $8T/E$. No timing parameter is shared across purchases.

## Which delay comparisons imply the agreement?

Match payments by directed contact and ordinal. Keep the delivery record but omit the timing equation for **112[37] to 81[51]** throughout. The test asks whether the other matches force $L=T$ and $8T=nE$. It uses compared books after settlement. It does not predict the existence of the withheld delivery from an unseen book.

Give each directed contact a base delay between closes. Allow signed adjustments at each home for the entire ordered list of payers at launch and at receipt. Allow a further signed adjustment shared by the first three issues from a given funded close, separately for 233 and the later grant. Require positive total delays and respect the strict order of the signed entries.

Subtract the receiving adjustment from the date at each close. The remaining handling term is the sum of both adjustments at the sending close. Each measured span has matching endpoint lists, so the subtraction preserves all three spans. Sum prices along [tree paths](handling.py) and impose every remaining edge as a closed path equation. Exact integer elimination tests the two identities. Equal delays with zero adjustments admit all strict orders, checked separately on each purchase. A free linear difference can therefore move a little in either direction while keeping strict order. A free ratio means the proposed identity is undetermined.

The original 48 purchases left $L-T$ free even with directed prices alone. On the development preparation a smaller grant of 20 at either upstream site still leaves it free, with the ratio fixed. At 32 both development purchases and all 94 further purchases force agreement. **A with 5 and 31, funded at 186**, leaves the ratio free. No missing meeting accounts for the failure.

## The comparison reduces to two exits

Number the three issues immediately after the new grant in order. With the grant at 149 their recipients are **112, 190, 186**. At 186 the recipients are **149, 233, 145**. The first exit goes to 112[37] directly or via 149[20]. Keep the first exit in every test. Dropping an equation retains the issue and receipt in the signed books.

| Other exit kept at the new grant | $L=T$ at 149 | $L=T$ at 186 |
|---|---:|---:|
| Second and third | 48/48 | 48/48 |
| Second alone | 48/48 | 48/48 |
| Third alone | 0/48 | 3/48 |
| Neither | 0/48 | 0/48 |

The three exceptions with the third alone are A with 12 and 44, 27 twice or 44 twice. These omissions concern just the funded close. All other retained matches are available.

The second alone suffices even after dropping **every** timing equation for a launch at 233[5]. Thus the original grant can have a different adjustment on each of its issues. The result below still holds.

**Exact sensitivity.** Let $f_1,f_2,f_3$ be the additional delays due to the later grant on its three issues, over and above ordinary contact and list costs. Allow them to differ. In every compatible assignment,

$$
L-T=f_1-f_2.
$$

To see this, drop the third equation. From the first exit through 112[37] the intermediate closes have just one incoming match each and no other retained exit. The omitted arrival at 81 is essential here. Subtract $f_1-f_2$ from the dates along this path, including 112[37] and excluding the funded close. Only the first exit changes delay. The two retained exits now share the adjustment $f_2$. Their linear equations imply equality by the second-alone check. The shift leaves $T$ and the earlier launch at 112 untouched, proving the formula. This use of the linear identity needs no positivity of the shifted dates.

Conversely, from the equal-delay assignment, shift the same path by any sufficiently small amount and raise just $f_1$ by that amount. This preserves even the third equation and all strict orders. Dropping both side equations permits the same change with a shared adjustment. Hence knowing $|f_1-f_2|\leq b$ would give exactly that error bound on the sender comparison, sharp for small $b$. The needed measurement concerns the **additional** costs of the first two issues. Equal raw flight times are unnecessary. Any measurement using $L=T$ to calibrate these costs would be circular.

## Other handling rules

Each entry gives **both identities / ratio only / equality only / neither** out of 48. The first three rows add terms to the full ordered lists. The next two replace those lists with a rule for individual payments. All retain the common adjustment at each funded intake.

| Rule | Grant at 149 | Grant at 186 |
|---|---|---|
| Cost per receiving home and number of later receipts in the intake | 48 / 0 / 0 / 0 | 47 / 0 / 1 / 0 |
| Cost per sending home and issue position | 48 / 0 / 0 / 0 | 43 / 0 / 5 / 0 |
| Both costs together | 45 / 0 / 2 / 1 | 8 / 9 / 1 / 30 |
| Delay per contact, issue position and ordered list of subsequent payers | 45 / 0 / 2 / 1 | 11 / 0 / 2 / 35 |
| Same rule with each two-payer wait given its own delay | 20 / 2 / 2 / 24 | 10 / 0 / 0 / 38 |
| Original full lists, omit every timing equation on 112 → 81 | 48 / 0 / 0 / 0 | 24 / 21 / 1 / 2 |
| Original full lists, omit every timing equation touching 81 | 21 / 3 / 0 / 24 | 1 / 22 / 0 / 25 |

Following the [comparison without forward delays](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/WITHHELD.md), the penultimate row removes the price of every payment on the tested direction, including the earlier delivery. Both identities survive on all 48 with funding at 149. Removing the rest of 81’s timing costs 27 of these agreements.

The [short wait comparison](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/THIRD.md) motivated separating long waits. A home can start with two consecutive receipts from the same payer. Count the later payers from the receipt matched to the actual issue. Taking the first occurrence of the payer can add a spurious wait. The [single purchase flight test](../../../../../openRSI/switch/transit/intake/dial/radar/WITHIN.md) concerns times from issue to receipt. Here we compare closes, which also include handling.

## When can observers know both answers?

Take the six [earlier preparations](CHAINS.md#a-six-row-certificate) with both upstream preparations. Give each observer the entire history behind a receipt, by following local predecessors and matching receipts to issues. This is more information than the single registered report. As in the [comparison at 170 and 131](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/WHEN.md), only matches available by that stop can supply equations. Use the original full lists with common funding adjustments.

At **81[51]** the ratio follows on all twelve, but the sender equality remains free on all twelve. The table gives the first intake close at which both follow. Each triple is in order **81, 54, 112**. The replay checks the listed close and its immediate predecessor among closes. Once the endpoints are present, further equations can only narrow the possible dates.

| Buyers | Grant at 149 | Grant at 186 |
|---|---|---|
| A with 12, 25 | 73, 94, 71 | 70, 92, 57 |
| A with 25, 27 | 71, 92, 66 | 70, 92, 57 |
| A with 31, 31 | 68, 92, 65 | 68, 92, 60 |
| A with 46, 71 | 68, 92, 66 | 73, 95, 64 |
| B with 27, 31, 50 | 68, 90, 65 | 70, 92, 57 |
| B with 31, 46, 50 | 67, 90, 60 | 70, 92, 59 |

Thus 81 needs **16 to 22 more receipts** in these histories. The counts describe when a comparison becomes possible. They assign no duration to that wait.

## Can the three observers read the ratio at those stops?

Give the three observers their signed entries since the purchase through 81[51], 112[37] and 54[79], including their starting receipt numbers. Include all delivered reports of the registered pair 81 and 112 through those stops. Restrict the comparison to the 95 purchases with fixed $8T/E$. No preparation label, buyer list or later receipt enters the input.

| Input | Distinct inputs | Most correct exact ratios out of 95 | Largest spread in $8T/E$ |
|---|---:|---:|---:|
| 81 | 9 | 63 | 2 |
| 112 | 8 | 62 | 1 |
| 54 | 7 | 81 | 1 |
| 81 and 112 | 14 | 75 | 1 |
| All three | 19 | 89 | 1 |
| All three with their mutual causal order | 22 | 89 | 1 |

Group identical inputs and choose the most frequent answer per group. This gives an upper bound attained by a lookup on this very menu. The last line adds all precedence relations between entries in the three prefixes, including those mediated by other homes. At either funding site, A with 25 and 31 and A with 27 and two extra units at 46 have the same three prefixes, reports and mutual order but give 36 and 35. The extra budgets differ. Knowing the budget could separate those cases. The sharp worst absolute error in $T/E$ on this menu for the last line is **1/16**, attained by taking the midpoint in each group. This is a limit on the specified information. Other registered peers or fuller histories may resolve it.

A check with larger grants separates two omissions. With 65, 128 and 257 at 149 on A with buyers 46 and 71 or 12 and 27, omitting only the last delivery equation still gives both identities on all six. On A with 12 and 27, omitting **all** timing involving 81 gives neither at 65 and both at 128 and 257. These exploratory cases are outside the 96. Run **python -IB launch_native.py --larger** to repeat them.

## Funding at the sender

We first added one or two units at 112[37] on the six cases in the table. At either amount the second issue goes to 141. In four cases it joins 104. Those four and only those four force $L=T$ under directed prices alone. Removing the timing equation to 141 frees the difference in all six. With signed terms for intake width three of the four survive, losing B with 27, 31 and 50. With full lists none survive. The ratio at 54 still follows throughout. The upstream test changes which observers can compare exits.

## Replay

Run **python -IBS launch.py** here for all comparisons, including the [earlier timing correction](ORDER.md#where-the-error-bound-holds). With the native dependencies run **python -IB launch_native.py** to repeat the preparations in both traversal orders. The replay verifies the signed entries independently by clearing the supplied grants, checks the reports at the meetings and compares decompressed bytes.

| Archive | SHA-256 of uncompressed JSON |
|---|---|
| [Sender grants](launch.json.gz) | `1c64f192fc1dd703ff4ee9602303141a6a55bfb510cc5a2362aa1d8c35d59212` |
| [Upstream grants](upstream.json.gz) | `67e862ddb40bc99f57cdc119aa7f0f4a85301469e80190901c0163426cdbce62` |
