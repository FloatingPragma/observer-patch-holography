# What survives when receipts and issues have separate origins?

**2b · OW-27 calibration.** Suppose each of eight observers can measure all intervals between its receipts and all intervals between its issues in compatible units. On the [same 168 signed histories](SPANS.md) exactly one independent linear combination of the eight round-trip delays follows without timing a receipt against an issue. A second comparison can reject reciprocal transfers. Both use only directed tickets and local intervals.

The records are from [level-indexed repair v0.1](../../SPEC.md), bounded Level 202, seed 1486. The final law has not been found. The [replay](replies.py) checks the ticket structure and constructs possible durations consistent with the order. These durations are supplied in the controls. A physical measurement of them remains open.

## Recovering the two comparisons

The working links make one circuit and two branches. Take the circuit in this direction and return to 38.

$$
 38\to23\to10\to3\to8\to21\to38 .
$$

The branches are 23–40 and 8–19. Every directed working link appears at least five times in each history. Ignore the sink at 42. Subtract the local date of the first issue from every issue date at a home and the date of the first receipt from every receipt date there. For a matched payment from $u$ to $v$, compute
$$
 A_{uv}=\text{relative receipt at }v-\text{relative issue at }u .
$$

Assume the delay $d_{uv}$ including any booking time is fixed for repeated payments in that direction. The first test is that all tickets on that link give the same $A_{uv}$. Two tickets give one gap at each end. If each home instead has one unknown constant unit shared by its two lists, the ratio of these gaps fixes the conversion on that link. Check every repetition and require consistent ratios around the circuit before using a common unit. A unit of physical time still has to be calibrated.

Write $I_u,R_u$ for the two first dates in any common reconstruction. Then $A_{uv}=d_{uv}+I_u-R_v$. Let $z_u=R_u-I_u$ and $D_{uv}=d_{uv}+d_{vu}$. Hence
$$
 D_{uv}=A_{uv}+A_{vu}+z_u+z_v.
$$

* **Alternating sum.** Add and subtract the consecutive $A_{uv}+A_{vu}$ around the circuit, starting with plus. Each unknown $z$ cancels and the result equals the same alternating sum of $D$.
* **Directional difference.** Sum $A_{uv}-A_{vu}$ in circuit order. The origin terms telescope. The result is the total forward transfer time minus the reverse total. Reciprocal transfers require zero. Cancellation can hide separate asymmetries.

Both predictions are unchanged by translating each home clock independently. Neither uses an order between unrelated payments.

**Reciprocity test.** Given a positive stationary directed fit, zero directional difference also suffices for a reciprocal timing fit. Translate each whole home clock by $k_u$, solving $k_v-k_u=(d_{vu}-d_{uv})/2$ on each link. Propagate from one home along a spanning tree. The unused edge agrees exactly when the directional difference vanishes because the graph has just one circuit. Each new delay is the positive average of the original two directions. Thus the test determines whether reciprocal delays are possible given free clock origins. It does not identify the actual one-way delays or guarantee a spatial realization.

## Why the missing comparisons matter

Start with the [strict realization](REPLIES.md#why-every-interior-point-works) with every working delay $1/5$ of a receipt tick at 38. At each home shift all receipts by $h_u$ and all issues by $-h_u$. All within-list intervals and all signed records agree. Every sufficiently small choice works, since the local orders are strict. A global translation restores any chosen origin. Both directions of a link acquire the same additional delay $h_u+h_v$. Even on a static spatial interpretation, small independent changes of the lengths around the equal-length hexagon are possible. For example, triangulate a regular hexagon from one vertex, hold the three diagonals fixed and vary the sides slightly. The four strict triangles still fit in the plane. The two branches attach freely.

If $\sum_e c_e D_e$ is determined for all allowed dates, vary one $h_u$ at a time. The coefficients incident at each home must sum to zero. The two terminal homes force the two branch coefficients to vanish. The other six coefficients must alternate. This proves the one-dimensional claim. Inequalities on possible delays can still be informative.

A single measured interval joining a receipt to an issue at a home determines its $z_u$ from the within-list intervals. One such comparison at **each** home suffices for all eight round trips. Omitting any home leaves its shift free even if all other local intervals are known. This minimum concerns individual local intervals with independent link lengths and no external synchronization. The [two-link test](REPLIES.md#what-two-additional-measurements-would-settle) needs only three homes, one of which already supplies its mixed intervals.

## A test of the spatial interpretation

[Allowing time at dispatch and intake](BOOKING.md) retains both circuit comparisons. In the example below even small hidden delays can restore a line. The follow-up gives the exact thresholds.

Use 20,000 units per uniform receipt gap at 38. At the strict example all transfers take 4,000 units. Keep receipts fixed and advance every issue on 38→23 by one unit. Then do the same on 23→38. These are separate proposed dates for the same signed records. All strict local orders and repeated delays survive.

| Control | Directional difference | Alternating sum |
|---|---:|---:|
| Equal delays | 0 | 0 |
| Increase one direction | 1 | 1 |
| Increase both directions | 0 | 2 |

Suppose the additional mixed intervals establish all round trips in the last control. Interpret half of each as a static distance at unit speed with no other delay. A closed route on a line must have a choice of signs for its lengths that sums to zero. Five lengths of 4,000 and one of 4,001 have odd total. The smallest absolute signed sum is one. The line fails even with errors whose absolute sum on the six lengths is less than one. The triangulation above works here since the smallest triangle slack at equal sides exceeds 1,000. A planar interpretation survives. This example distinguishes a line from a plane on these assumptions. It establishes neither three dimensions nor a gravitational cause.

**Withhold the mixed interval at 3.** In the last control, shift 3's receipts by half a unit and its issues by minus half a unit. The gaps before the shift are at least three units. This preserves both lists of intervals separately and all other local intervals. Now the two lengths touching 3 grow by half a unit each. In half units one line realizing the new lengths is

| Home | 38 | 23 | 10 | 3 | 8 | 21 | 40 | 19 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Position | 0 | −8002 | −2 | 7999 | 16000 | 8000 | −16002 | 24000 |

## A line can fail even without mixed intervals

Keep those original reciprocal lengths of 4,001 and 4,000. Use ten times finer units, so the lengths are now 40,010 and 40,000. Choose **different within-list intervals**. For each history fit the signed order with at least one fine unit between adjacent entries and 200,000 per receipt gap at 38. The [date construction](replies.py) uses the [departure inequalities](REPLIES.md#why-every-interior-point-works) and then places three issues to the sink exactly one fine unit before their next receipts. These are entries 9 at 38, 4 at 10 and 6 at 3.

On all 168 histories, each circuit home now has both an issue followed by a receipt one unit later and a receipt followed by an issue one unit later. The readers are given only the separate lists of intervals and their local interleaving. In any alternative fit preserving those data, the issue list and receipt list can each only translate. Their relative translation changes $z_u$ by strictly less than one in absolute value, since either sign of a larger change would violate one of the two strict comparisons.

Hence the inferred half round trip on each circuit edge can move by less than one unit. The smallest absolute signed sum of the six original lengths is ten. The combined changes are less than six. **If the entire transfer time measures travel, no static line fits** these supplied intervals, even with none of the mixed durations supplied. A plane still fits. [Dispatch and booking delays](BOOKING.md) can restore a line, with [different limits for serial service](SERIAL.md). This conclusion depends on the within-list durations in this control. Order alone admits the [line realizations](REPLIES.md#why-every-interior-point-works).

Run `python3 -IBS replies.py` here. It checks the two cycle readings, all eight single-home omissions and the signed sums, together with the [flight and handling checks](REPLIES.md).
