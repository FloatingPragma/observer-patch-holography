# Can the buyers remove a clock ambiguity themselves?

[A prediction at 81](MEETING.md) uses reports from 14 on an ordinary purchase to determine who meets an extra payment on a changed copy. After 32 correct answers in 36 tests on B, the revised rule got the exact close and ordered payers in all 77 reserved tests on A.

[A two-unit reply at 233](ANSWER.md) lets 186 compare two intervals with all timing equations touching 233 removed. A forecast of the payment route succeeded on 45 purchases. The four-round prediction failed on all 21 where the external comparison determined a duration.

**2a and 2b · Level-indexed repair v0.1, bounded Level 202.** A and B can each spend the original 84 units among the original twelve buyers so that **every successive intake gap at 0 and 5 is fixed in local round units** and the round at 110 through 83 has the same price as the one at 0 through 5. This result uses a separate calibration for each purchase. The only assumption about prices within a purchase is a constant positive duration for each directed contact from one intake close to the next as defined below.

| Opening | Change from seven units each | Gaps at 0 | Gaps at 5 | Price through 83 in rounds |
|---|---|---:|---:|---:|
| A | Move one unit from 44 to 0 | 53 of 53 | 50 of 50 | 1 |
| B | Move one unit from 44 to 5 and another from 44 to 14 | 50 of 50 | 52 of 52 | 1 |

**These changes are minimal for the joint test** among integer purchases at these twelve buyers, counted in units moved at ordinary priority. Both winning comparisons repeat at reversed priority at 27. The purchases were selected by searching the possible payments. The repeats test the orders. This is a finite design result. A clock realizing the assumed prices, a physical time unit and the final law remain open.

[A forecast at observer 110](RETURNS.md) tests what an earlier mark says about the next reply and two independent books. It predicts 24 of 25 new replies. The same forecast gives both duration ratios in 23 of those 25 under the signed handling model. [A fourth reading](FOURTH.md) shows why even a fixed sum of all delivered credit counts can fail as a clock.

In the [paired experiment at 106 and 143](CLOCKS.md), one earlier report predicts a later mark and two conditional clock ratios on all 90 new purchases. The same test gives a limit on clocks reset from the first outgoing door.

The [three-mark forecast](OFFSETS.md) at 79 predicts all 66 replies at 110 on another opening. A separate comparison on the same books tests which intervals survive shifts of the clock reading that depend on the last payer.

The [exterior comparison](EXTERIOR.md) tests the two duration ratios after allowing a common price table for five local readings as well as a separate price for each contact. Six readers sit out the calibration.

The [handling test](HANDLING.md) allows the time at either end of a contact to depend on how many receipts arrive together. All 205 gaps survive nonnegative extra handling costs. The round comparison on A can change.

## What is compared

Use the [q97 preparations](../../SOURCE.md) at 18's receipt 57, with the same cut, contacts, stocks, hands and seed 1477. A uses the earlier grants $(3,3,0,0,0)$ and B uses $(4,1,1,0,0)$ at 5, 12, 25, 35, 27. The twelve buyers are 0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50 and 71. All grants arrive at the purchase. Match issues to receipts by ordinal on each directed contact. No further grant intervenes.

Keep [the same event definition](../../../../../openRSI/switch/transit/intake/README.md). A close is the last of consecutive receipts. For a station occupied at the cut, the first service after a close pays up to three successive issues, stopping at an intervening receipt or the end. Use transfers between occupied stations in those services. A matched arrow goes from the sender's previous close to the recipient's close containing that payment. Give each ordered pair a positive duration $d_{uv}$ shared by all its arrows within this purchase. Preserve strict local and payment order, including events that are not closes.

Write $R=d_{0,5}+d_{5,0}$ and $T=d_{110,83}+d_{83,110}$. In each trial the [independent calculation](choice.py) checks $T=R$. For each pair of successive closes at 0 or 5 in that purchase, it also proves that the difference of dates is a particular positive integer times that purchase's own $R$. These differences can span many rounds.

The [earlier eight records](../../../../../openRSI/switch/transit/intake/CLOCK.md) fix 814 of 826 gaps when each purchase has its own prices. They retain the same ambiguity as before. The new purchases change the comparison available within a run. Pooling them with those eight uses a stronger hypothesis.

## Why one unit fails on B

In a connected set of closes pick a root. Sum signed directed prices along paths to every close, with a minus sign when following an arrow backward. Every remaining edge supplies a linear equation saying the two paths agree. The equations suffice for consistent dates on the component. Use integer elimination to test whether a difference is forced. The [reader](read.py) uses the upstream implementation of these equations and checks strict feasibility separately. To find the prospective integer multiplier of $R$, first set all prices equal and count signed steps. Then subtract the proposed multiple of $R$ from the symbolic difference and check that the remainder belongs to the equations' span.

At seven units each, both A and B allow $T$ to vary at fixed $R$. On A add a small amount to $d_{110,83}$ and subtract it from $d_{151,114}$. On B instead add it to $d_{83,114}$ and subtract it from $d_{110,83}$. All equations survive. The [survey](survey.json.gz) covers the 132 ordered choices of distinct donor and recipient for a single unit on B.

* On 130 choices the same B perturbation works.
* Moving from 44 to 5 or from 44 to 14 defeats it. On each, additionally decrease $d_{125,90}$ and increase $d_{158,125}$ and $d_{203,162}$ by the same small amount. This again leaves all equations intact.

To verify a perturbation, give one close in each component value zero and propagate the proposed differences. The check visits every edge and rejects conflicting values. For the zero-unit and exceptional cases the check also constructs strict dates for both signs of the perturbation.

Why do the linear alternatives on the other 130 remain possible under strict inequalities? A uniform positive price admits a strict assignment on each actual release. For this existence proof alone, put a close at the end of its service half, with the other entries in strict order inside that half, issues before receipts. A retained edge crosses exactly one half. A finite strict assignment has a strictly positive minimum slack and every perturbation value is finite. Scale the perturbation at the closes down enough to preserve this slack and positivity, keeping other dates fixed. This is a witness to nonuniqueness. No service index enters a measured duration.

These exclusions concern the joint requirement, including $T=R$. They do not require a change of purchase just to make some other subset of gaps determinate.

## A four-arrow check of the remaining contrast

A separate experiment puts two rounds between the very same events. Whether their ratio transfers to earlier purchases remains open. Start from the same cut. Give two units each to 79 and 83 and one to 147. Each faces 110. Their first payments bring 110 from receipt 11 to 14 in one intake. It pays 79, 147 and 83. Station 79 has also paid 52, which pays back. Station 83 has paid 114, which pays back. Each of 79 and 83 gets two receipts, then spends two units including one to 110. Station 147's next door leads elsewhere. The matching closes give

$$
110[14]\longrightarrow79[21]\longrightarrow110[16],\qquad
110[14]\longrightarrow83[15]\longrightarrow110[16].
$$

Both paths share both ends. Their sums are equal for **any** dates assigned to these events. The equality compares the two particular exchanges, including local handling. Under the delay hypothesis it gives $d_{110,79}+d_{79,110}=T$ in this purchase. The delivered mark at 83 from 110 reads 14 and the returning mark at 110 from 83 reads 15.

Giving three each to 79 and 83 moves the middle closes to 22 and 16 and keeps the common ends. With just one at 83, keeping two at 79, only 79 pays back on this exchange. The first return closes at 110's receipt 15. Both earlier openings and both priorities at 27 repeat these tests.

## When can the earlier 826 gaps all be priced?

Under [common prices across the eight trials](../../../../../openRSI/switch/transit/intake/README.md), 818 gaps are fixed, and the round through 79 at 110 equals $R$. For the eight remaining gaps the only residual is $T-R$. If the ratio of these two particular rounds transfers from the five-unit test to those trials, the shared ends force it to be one. The gap 231 to 232 at 0 then takes 20 rounds. At 5 the corresponding gaps are 257 to 258 on moved A and 256 to 257 on moved B, both 30 rounds. Both priorities are included.

For a separate test keep the original buyer list and total cost. Starting from seven each, move one unit from 44 to 0 on A, or from 44 to either 5 or 14 on B. Extend common directed prices across the earlier eight trials and just **one** of these additional purchases at a time. Each raises the rank from 210 to 211 and puts $T-R$ in the span. On B neither single transfer alone fixes that contrast when allowed its own prices. Thus cross-purchase stability changes the answer.

The [pooled comparison](pooled.py) shows why the equality needs care. With fixed directed prices the eight trials use 422 directed contacts and constrain 152 of 208 two-way contacts to have round $R$. Either the pulse or the move from 44 to 0 adds the same missing equation, raising that count to 153. Equal prices on all contacts are always compatible with the ordered books here, since each retained arrow advances one service transition. This test removes one alternative, leaving 55 round comparisons free to differ from $R$. It does not measure a duration.

**If handling a double intake costs more**, even transferring all contact and handling prices between purchases can leave a difference. On A at ordinary priority, pooling the pulse with the eight forces $T-R=-h_{83}(2)$ in the [handling model](HANDLING.md). A small positive sending delay after a double intake at 83, together with the four price changes in the checker, shifts $T$ and preserves the entire recorded order. In contrast, pooling the move from 44 to 0 with the eight forces $T=R$ even here. On its own the moved purchase can still admit a difference.

Even a bound on transfer error would help. If each of the two new round durations differs from its earlier counterpart by at most a fraction $\epsilon<1$ after a common change of units, their equality bounds $T/R$ between $(1-\epsilon)/(1+\epsilon)$ and $(1+\epsilon)/(1-\epsilon)$. Hence each remaining gap is within $2\epsilon/(1-\epsilon)$ rounds of the stated integer under the earlier common-price premise. The books give no independent numerical bound on this error.

## Verification

Run **python -IBS read.py** for the [paired exchanges and three changes](books.json.gz) and **python -IBS choice.py** for the independent prices, alternatives and lower bound. Both read ordered words and repeat the payments from the signed cut. The records include the complete suffixes, the two registrations at 110 and 83, additional readers outside the original roster and collector totals. Both directions of the direct marks are matched to the opposite receipt counts. The readers contain the uncompressed archive digests.

With the native dependencies run **python -IB acquire.py** and **python -IB survey.py**. The first [acquisition](acquire.py) repeats the preparation and verifies the cut before each purchase. The [second](survey.py) uses the earlier listener protocol. Both compare forward and reverse service traversals through settlement. The [live path test](../../../reply_area/four/response/live/README.md) studies a different apparatus where purchase ordinals are directly available.
