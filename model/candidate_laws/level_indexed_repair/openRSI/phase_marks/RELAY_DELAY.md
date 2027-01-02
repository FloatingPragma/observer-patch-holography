# Can an extra cycle make the next receipt arrive sooner?

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** Time the gap from receipt 24 to 25 at observer 10. Change the funding after its 114th entry. A whole extra cycle of payments now fits inside the gap. **Two clock calibrations predict opposite signs for the change in this gap.** Repeated delays around the cycle predict longer. Repeated timing of the same earlier records at 38 and stable transfers predict shorter. The decisive evidence is the order of two payments at observer 23.

The [replay](relay_delay.py) establishes the order reversal and the matching records. It constructs both timing alternatives. No phase operation is needed. Physical durations, clock conversions and the transfer assumptions remain open.

[Late choice](acquire_delay.py) · [Native trials](delay_trials.json.gz) · [Measurement at the two endpoints](BALANCE_METER.md)

## Follow the same tickets

After first clearance use reversed priority, shift, route and command zero, thresholds 113 and 118. Give 10 exactly 66 units. Wait for its posting 114 to collector 42, at a completed service. Its balance is one. In H now release 37 further units at 10. In L withhold them through the next clearance. Exclude all later probes and catch-up grants from the timing comparison.

The H payment books reproduce the [original 103 paid up front](RESETS.md). All 30 possible cuts with deficit 37 in [the earlier archive](all_balances.json.gz) reconstruct the same L payment words. They represent one comparison. Both arms now also have the same admission record up through posting 114, a difference from comparing 103 and 66 at the outset.

Count signed entries at each home from one in this segment. Write 23[77] for entry 77 at 23. Match the nth issue on a directed link to the nth receipt on that link.

| Payment | H, 103 extra | L, 66 extra |
|---|---|---|
| 23 to 10, no. 13 | 23[77] → 10[111] | same |
| 23 to 38, no. 13 | 23[78] → 38[31] | same |
| 23 to 10, no. 14 | 23[82] → 10[118] | 23[82] → 10[115] |
| 10 to 23, no. 31 | 10[116] → 23[81] | 10[118] → 23[83] |
| 38 to 23, no. 6 | 38[34] → 23[83] | 38[34] → 23[81] |

At 10 the two arrivals from 23 are receipts 24 and 25. Receipt 24 leaves balance 4 in both arms. Each complete triple pays 3, 23 and collector 42 in that order. Both arms finish one at 10[114]. Only H has a second triple before receipt 25. It ends at 10[117], one of the [eight balance flips](PARITY_WORK.md).

At 23 the two dispatches to 10 occur at local receipt counts 39 and 41 in both arms. The distinguishing question is **who paid 23 immediately before the second dispatch?** In H it was 10. In L it was 38.

There is a recorded path out and back. At 38 the entries from 31 to 34 are a receipt from 23, an issue to 42, a receipt from 21 and an issue to 23. The first receipt raises the balance from one to two. The collector issue spends that spare unit. The input from 21 funds the return. The outgoing door has advanced in the meantime. The return follows the ping in the signed order. No reflected copy of the same payment is assumed.

Follow every earlier local entry and every contributing issue backwards from 38[34], inclusive. The prefix lengths in home order $(19,8,21,38,23,10,3,40)$ are $(10,34,22,34,78,112,70,26)$. All **386** compact entries agree byte for byte. This is the causal past in the segment's payment records. This past reaches 10 only through entry 112. Every admission in it also matches. The decision after 114 lies outside this past. This is a statement about causal order inferred from the matched payments. It does not put the two events in an order on a global clock.

**Controls.** The laboratory tried every further grant n from 0 through 37 at this same stop in both worker traversals. At the stop 38 had reached entry 32. The same 386 entries lead to its dispatch in every trial. The return at 23 comes before its fourteenth payment to 10 for n = 0 or 1 and after it for every n from 2 on. The full extra triple first appears at **three**. At n = 1 the dispatch to 10 is entry 83 at 23 and a receipt from 3 intervenes at 10. Matching a fixed index or treating an order reversal alone as a full triple would fail.

After clearance admit any remaining units at 10, making 103 in total. All directed payment totals agree. Across these 38 choices observers 19 and 40 each have just one complete payment book, while 10 has 38 and 23 has 13. The [five-probe measurement at 40](DISTANCE.md) must start before the missing units catch up. On the matched copies with no further grants at 10 it gives initial count 22 then 01010 for H and 14 then 10011 for L.

## What one local timer predicts for another

Use independently calibrated elapsed intervals in common units, with a stationary rate comparison between observers and the same conversion in both arms. No common time origin is needed. Define the following readings separately in H and L.

* G is the duration at 10 from receipt 24 to 25.
* B is the duration at 23 from entry 77 to 82. Let $d=G-B$ measure the change of transmission and registration delay from ticket 13 to ticket 14.
* s is the duration at 23 from 77 to 78. E is its time from 78 to the return from 38.
* $m_H$ is the interval at 23 from 82 to 83 in H. $m_L$ is the interval at 23 from 81 to 82 in L.

Write $\Delta$ for H minus L. The return order gives $E_H=B_H-s_H+m_H$ and $E_L=B_L-s_L-m_L$. Thus

$$
 \boxed{\Delta E=\Delta G-\Delta d-\Delta s+m_H+m_L.}
$$

Keep E out of the calibration. If the two margins have positive sum and the changes of d and s together are bounded above by b, 10 predicts $\Delta E>\Delta G-b$. This comparison needs no assumptions about the duration of a triple. If the margins can vanish use a weak inequality.

**Isolate the extra triple.** Let $\tau$ be the duration from 10[114] to 10[117] in H. In each arm let C be the time from receipt 24 to the first completed triple plus the time from the last completed triple to receipt 25. Then $\Delta G=\tau+\Delta C$. The stronger prediction uses a repeated C and repeated d and s, with positive total margin,

$$
 \boxed{\Delta E>\tau .}
$$

For a separate test at 38 let W be its duration from 31 to 34. With unchanged summed travel and registration delays on the two legs, $\Delta W=\Delta E$. A rule assigning W from the identical recorded past alone would give $\Delta W=0$. For a positive $\tau$ this is incompatible with the other repeatability assumptions. The records alone do not say which assumption fails.

**The competing clock prediction.** Suppose s and W are fixed by their respective past payment and admission records alone, with the same initial clock calibrations. Both intervals end within the matching past. They repeat. Keep the change d and the summed flight and registration delays on the 38 round trip fixed. Then $\Delta E=0$ and
$$
 G_H-G_L=-(m_H+m_L)<0.
$$
This needs a positive total margin. Repetition of C would instead give $G_H-G_L=\tau>0$. A single resolved sign on 10's own clock distinguishes these two sets of assumptions. Without a resolved sign keep both. A duration that depends on additional fields, local waiting or registration delays can escape the payment-only rule.

For finite precision let $|\Delta C|\le c$, $|\Delta(d+s)|\le b$ and $|\Delta(E-W)|\le f$. Then $|\tau-\Delta G|\le c$ and $\Delta W\ge\tau-c-b-f$. Use the lower end of the measured interval for $\Delta G$ in the direct bound $\Delta W\ge\Delta G-b-f$. Absolute flight times and equal full service periods are unnecessary. A common issue count or equal payment words cannot certify any of these error budgets.

**Control.** [One wait at 23](REGISTRATION.md) keeps all flights and the timing at 38 fixed yet gives a 33-unit extra triple against a 28-unit wait. Check registration independently. The [two-unit comparison](REGISTRATION.md#check-one-exit-at-3) tests a separate bound by enclosing 3 with 10.

## A conditional prediction for release at 19

One can use the shorter-gap calibration without assuming repeated end delays. Suppose the first part from receipt 24 to posting 114 takes the same time in both arms, as it does for a deterministic clock using the identical history up to that decision. In L time the remaining wait Q from 114 until receipt 25. Then **the entire H interval from 114 to 117 is shorter than Q**. More generally let a bound the absolute change of the first part, b bound $|\Delta(d+s)|$, f bound the absolute change of the summed return travel and registration delays, and w bound $|\Delta W|$. The identity above gives $\tau\le Q+a+b+f+w$. Take all these bounds in the same transferred units.

The H balance just **after** the grant at 114 is 38. At 117 it is 35. The native replay branches at each stop, withholds all later inputs, clears and gives one test unit to 10. Both replies and both prefixes through the stops match the [independently measured relay trials](BALANCE_METER.md). Thus 3 and 23 can resolve these two balances. A clock-dependent answer key would invalidate the next inference.

Assume the [single fixed autonomous instrument](RESETS.md) gives these certain answers on copies without side information. Include the whole drive. Write t for the uninterrupted time between the two readings, starting after the admission. Then $0<t\le\tau$ and the single-flip bound is $E_H t\ge\pi\hbar/2$ for its mean excitation above the lower bound. A freely switched generator need not pay this price.

Use the [spherical source, timing and independent optical tests](FALL.md#the-physical-premises) on H, including the tangent pilot, spacing ratio at least one, sine ratio at most one half, and coverage $Z\ge\eta G_{\rm N} E_H$ for known $0<\eta\le1$. Use light-speed units and 40's stationary clock for all transferred durations. Here Z is the mass length divided by 40's lapse, D the radial crossing time and g the initial inward acceleration for a separate local release at 19. The seven return intervals at 40 from receipt 1 to 22 still enclose the same source windows. The flip lies inside one of them. Thus their total T obeys $T\ge14D+t$. The [release inequality](FALL.md#predict-the-release-without-using-it-in-the-fit) gives $gD^2\ge2Z/3$. Consequently
$$
 g\,t(T-t)^2\ \ge\ \frac{196\pi\eta}{3}G_{\rm N}\hbar .
$$
Maximize $t(T-t)^2$ over the allowed interval. With $X=\min(T/3,Q+a+b+f+w)$ the held-out prediction is
$$
 \boxed{g\ \ge\ \frac{196\pi\eta G_{\rm N}\hbar}{3X(T-X)^2}.}
$$
The low-funding comparison sharpens the single-flip prediction only if its certified upper bound falls below $T/3$. The high-funding geometry and coverage are needed only on H. Comparing clocks across the preparations still requires a measured conversion. No mass, duration or gravitational response has been assigned from a grant count.

## The eight intervals from receipt gaps

Here is a way to test the local delays with more of the same records. Use the original immediate 103 for each priority separately. Its reversed payment words also hold in H. Test any equality of physical delays across funding schedules independently. Let $G_j$ be the elapsed time at 10 from receipt j to the next. Suppose the time to the first completed triple depends only on the initial payer a, and the time after the final triple only on the final payer b. Their sum is $C_{ab}=U_a+V_b$. Apply this hypothesis only to the indicated gaps. The number of triples inside them is read from the signed words.

Exactly one complete triple separates the receipts at starts

$$
 j=1,2,7,8,13,14,16,17,23,27,30,32,33,34,35,36,38 .
$$

Use $x=G_1=C_{23,3}$ and $y=G_2=C_{3,23}$. For ordinary priority use $z=G_7=C_{23,23}$. Then $C_{3,3}=x+y-z$. In reversed priority the single-triple gaps give only x and y. Use $z=G_{24}$ **in L**, conditional on the same two end delays across the change of funding. Keep all other single-triple gaps as checks of the repeated sums for their two payers.

For each row below the receipts enclose exactly two complete triples. Subtract the indicated sum from $G_j$ on the corresponding 103 preparation to predict the elapsed interval from signed entry $k-3$ to k at 10. All differences must be positive for resolved flips.

| k | 21 | 48 | 75 | 98 | 117 | 125 | 148 | 175 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| j | 3 | 9 | 15 | 20 | 24 | 26 | 31 | 37 |
| Ordinary | x | $x+y-z$ | y | x | x | z | x | x |
| Reversed | z | y | y | y | z | y | x | x |

Even if the calibration from L fails, the difference of the reversed intervals ending at 21 and 117 must equal $G_3-G_{24}$ in H under the within-arm hypothesis.

**An independent pulse test.** To compare the intervals ending at 75 and 125 use arrivals from 10 numbered 19–20 and 32–33 respectively at each of 3 and 23. If each relay's arrival has the same signed offset from its associated collector completion at both ends of a pair, that arrival gap measures the interval. A stable local gain then suffices for their ratio. At 3 both signed segments including the arrivals are $(10,-42,10)$. At 23 the first is $(10,-40,10)$. The second is $(10,38,-38,-40,10)$ in ordinary priority or $(10,-38,-40,10)$ in reversed priority. A duration fixed by the segment alone at 3 gives a ratio of one. A duration strictly increased by inserting those extra contacts at 23 gives a ratio above one. Both cannot describe the same pair with those offsets. A timer sensitive to earlier history or to changed delays remains possible.

## Controls with all flights held fixed

The [integer replay](relay_delay.py) gives two strict assignments of dates for the reversed arms. It uses the [direct transfer convention](../clock/returns/PRIORITY.md) with unrestricted local handling. Every internal payment takes 1/10,000 of a displayed time unit. Each assignment preserves every local order. The transfer graph has 371 issue vertices in H and 239 in L, including collector issues. Match tickets recursively when both the local prefix and the incoming payment histories match, stopping at 114 for 10. This gives 230 shared dispatches. The repeated-return assignment uses the same dates for all of them. The other allows the dispatch at 38[34] to move. Place the required events in order, topologically extend that order and insert remaining dispatches with room for each flight. Both assignments even match every date through the laboratory cut. Time from receipt 24 to posting 114 is 12 in both arms. These assignments are possible readings of proposed timers.

| Assignment | $G_L$ | $G_H$ | $E_L$ | $E_H$ | $\tau$ |
|---|---:|---:|---:|---:|---:|
| Repeated end delays | 40 | 58 | 34 | 62 | 18 |
| Repeated return time | 40 | 28 | 33 | 33 | 12 |

Both have $s=1$ and $d=0$. In the second assignment the end delays total 16 in H against 40 in L. This exhibits the loss of the prediction when the end delays change. Neither assignment uses the repair schedule as a clock.

Run `python3 -IBS relay_delay.py` here. With the law dependencies installed run `python3 -IB acquire_delay.py` for the new trials. The replay checks both archived priorities, the low-funding reconstruction, the matched paths, the causal past, the receipt and pulse comparisons and the two timing controls. Interior sampling, a physical energy measurement and its gravitational coverage remain separate tests.
