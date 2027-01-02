# Can more news mean a shorter wait?

**2a and 2b · OPH-09, OW-26 and OW-27 · bounded Level 202, seed 1477.** At 35, after sending to 18, a further unit is available for 52. Will 35 send it before 18 replies? Change just the site of one earlier grant. **All 118 contributing signed histories and their purchases agree through the send to 18.** On the next receipt the earlier reply carries at least as much news from every peer. This rules out a class of clocks and leaves a testable alternative.

[Matched purchases](outside.json.gz) · [Two returns](echoes.json.gz) · [Reader](read.py) · [Timing model](chart.py) · [Earlier clock proposals](../WINDOW.md)

## One observer, one outstanding reply

Use the routed opening C in [the enrolled preparations](../RADAR.md). On separate copies pay one unit at 90 or 96 and let it settle. Then let 52 buy one. At 35, receipt 37 comes from 52. One issue to 56 starts a 14-transfer round trip ending at receipt 38. Now 35 sends its issue 38 to 18. Give 35 one extra unit just after this issue, local entry 76, before any reply. This is the same trigger throughout. No remote date enters it.

| Earlier buyer | Local entry at grant | Last entry from that buyer in the matched past | Transfers to vacancy | Next two entries at 35 |
|---|---:|---:|---|---|
| 96 | 81 | 61 | 12 to 274 | send to 52, hear from 18 |
| 90 | 25 | 21 | 53 to 207 | hear from 18, send to 52 |
| 46 | 172 | 152 | 88 to 274 | hear from 18, send to 52 |
| 69 | 90 | 74 | 64 to 311 | hear from 18, send to 52 |

The predicted words for 96 and 90 were 415203142 and 415230142. Both were recorded on both traversals. The numbers are local door codes. The comparison with 46 even keeps the final vacancy fixed. The four preliminary journeys match the [independent single releases](../rotation/launches.json.gz).

Match each ordered pair's numbered issues and receipts. Walk backwards along those links and earlier entries in each journal. At 35 just after issue 38 the visible part of another journal ends at its last carried issue. Its length is the issue count plus the credit attached to that issue. The reader compares each such prefix byte for byte, including 35's own 76 entries. The opening and the purchases at 52 and 35 are identical. Each different purchase is beyond its buyer's included prefix. This proves agreement on the funded payment past for this comparison. An experimenter informed of the earlier buyer has extra information.

## An exclusion from order alone

Let a local timer use that matched past to set the deadline for 35's enabled issue to 52 if no further payment arrives. Measure from receipt 38 in the timer's own units. A receipt wins an exact tie. Write $G$ for this deadline and $T$ for the elapsed reading at receipt 39. The order requires

$$
T_{90} \le G < T_{96}.
$$

Nothing is assumed about how quickly 35 acts *after* a receipt. Each reply is issue 57 from 18. At receipt 39 compare the latest carried credits of all 164 other homes appearing in either history, counting absent news as zero. **62 are higher with 90 and none lower.** The same counts hold for carried issue ordinals. With 46 and 69 the strict counts are 57 and 61. All earlier report histories at 35 agree. Four peers (0, 18, 52, 56) were registered separately on matching copies. The other reports and issue numbers are reconstructed from the signed orders.

Consequently no common elapsed reading nondecreasing in that final vector, given the identical earlier history and receipt count, works with such a deterministic local deadline. This includes every nonnegative weighted sum and every [earlier mixture](../WINDOW.md#two-readings-at-the-same-endpoints). In units of the preceding 37 to 38 interval the mixtures give 1 for 96 and $1+\theta$ for 90. Keeping them would require the normalized deadline at 90 to exceed the one at 96 by **more than** $\theta$. The proof needs neither an equality of remote delays nor a timing comparison across preparations in seconds.

This is a restriction on an exact readout. A stochastic deadline, unresolved ordering within a tick or a clock that also uses intervening issues is outside it. For instance adding $q$ per local issue to the earlier mixtures gives gaps $3+2q$ and $3+3\theta+q$ respectively. A common threshold can separate these two numbers precisely when $q>3\theta$. Using the very issue being predicted in the readout does not by itself predict its position.

## Two independent order tests

Before the extra purchase at 90 or 96 was introduced we tested three [openings](../RADAR.md) A, B and C. Launch at 35 or 52. Put one further unit at 35 when 56 replies, before the issue to 18. Compare the first two answers. Reverse the intake priority of 18 and 52 at 35 on separate copies.

| First buyer | A and C | B |
|---|---|---|
| 35 | 52 first either way | order follows priority |
| 52 | order follows priority | 18 first either way |

The second row preserves the credit of 35 seen at 18's receipt 56, namely 38 as on the unassisted launch. Putting the extra unit **after** the issue to 18 instead gives the send-before-reply order on A and C and reply-before-send on B, for either launch. On the 52 launch, C and B have identical earlier reports at 35 from all 162 peers. At receipt 39, 55 are higher in B. Here 12's funding differs at local entry 284 within its 287 visible entries. This is why the matched purchases above matter. Reversing priority at 35 also reverses two earlier intakes at entries 43 and 44. The exclusion above uses fixed priority.

For a second test launch at 35 and add **three** units at its receipt 37. It can now send three times and keep one spendable unit. Its next issue is again to 18. On A and C, 18 first pays 9. At receipts 55 and 56 it hears from 9 and 35 in either priority order, as predicted. On B it first pays 35 and the comparison disappears.

## Which intervals survive a change of handling?

Use the [prompt response model](../reserve_clock/README.md) as a hypothesis. The first three issues in a funded burst share a date. A remaining unit is served after recovery $W$. Priority changes only the order of exact coincidences, leaving emission and reception dates unchanged. With repeatable travel from 35 to 18 the second test equates $W$ at 35 to the time from 18's first receipt through its response to 9 and the reply. With common flight $f$ and prompt handling $h$, $W=2D$ where $D=f+h$. Recovery just below or above this puts the same payer first for both priorities and fails one book. This determines a ratio on 1477 independently of the microscopic team's 1486 experiment.

Even reciprocal links can have different prices. Choose $0<f_u<D$ per home, charge $(f_u+f_v)/2$ for a flight and $D-f_v$ for idle handling at $v$. Starting with the common-price chart, shift each issue at $u$ by $(f-f_u)/2$ and each receipt by the opposite amount. All issues had dates on the $D$ grid and receipts were offset by $f$. At one home each receipt group remains between the same possible issues. The response becomes eligible at the shifted issue date, and recovery between issues is unchanged. Induction preserves the words, local grant triggers, priorities and reports on these releases. No scheduler time is used as an observed duration.

In that family every prompt closed chain of $k$ transfers from receipt to receipt costs $kD$ because the endpoint shifts cancel. The chart replay checks the relevant turns. Normalize by the preceding $14D$ at 35. The reply after 90 takes $2D$, the one after 96 takes $8D$, and the enabled issue would come after $D-f_{35}+2D$. Hence

$$
1/7 < G/(14D) < 3/14 < 4/7.
$$

The measured order tests these **predictions** of the chart. The numerical durations still depend on the response assumptions. The extra travel alone can be any amount between zero and $6D$ exclusive. Direction of first receipt also changes with priority on a tie. These facts limit what this experiment can establish about physical distance, light bending or a source-dependent clock shift.

Run `python3 -IBS read.py`. The first panel checks 45 settings, 2,557 receipts and 19,298 registered entries including their prior histories. The four subsequent purchases are checked separately. In the model environment run `python -IB acquire.py` and `python -IB outside.py` to repeat both traversals with the plain journals and four registrations. Copies check reproducibility and are not independent samples.
