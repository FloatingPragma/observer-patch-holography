# Two local interval ratios test a fixed travel account

**2a and 2b · OPH-09, OW-26 and OW-27.** On one opening, 16 compares two successive intervals with 7 registered. Observer 83 does the same with 18. Each ratio is one in receipt ticks. Even if each observer chooses its own clock and rescales it on every run, a fixed positive price for each directed flight and a fixed nonnegative wait for each directed turn cannot reproduce **both** ratios unchanged across the specified runs.

[One-grant probes](RADAR.md) · [Earlier 52-first control](../README.md) · [Registered reports](partners.json.gz) · [Exact checks](turns.py) · [Native repeat](partners_native.py)

## Compare the intervals

Use the opening A in [the one-grant experiment](RADAR.md) on level-indexed repair v0.1, bounded Level 202, seed 1477. Repeat on its routed replacement C. Admit one unit at 81, 33 or 52 on separate copies before alternating any grants. Let it clear. Each interval below lies within the route of one grant, with no new funding between its endpoints.

| Observer and registered partner | Launchers compared | Observer receipts | Latest partner credits at those receipts | Flights in first interval | Flights in second interval |
|---|---|---|---|---|---|
| 16 with 7 | 81 versus 33 | 82, 83, 84 | 95, 96, 96 | 12 versus 6 | 2 in both |
| 83 with 18 | 33 versus 52 | 13, 14, 15 | 53, 56, 56 | 36 versus 30 | 4 in both |

In each row the two ordinary signed histories through the indicated endpoints agree across the two launches. So do **both directions** of passive reports through those receipts. The match is specific to the registration. With 33 registered instead, 16 sees 50→52 versus 50→51 on the first interval. With 16 registered instead, 83 sees 81→84 versus 79→82. The replay matches all registered reports to the directed tickets, in both service orders.

Let $X_u$ be 16's first interval with launcher $u$, and $Y_u$ the corresponding interval at 83. Each reader divides by its own following interval. The transfer hypothesis says only that the resulting ratio at 16 is unchanged between 81 and 33, and that at 83 it is unchanged between 33 and 52. A deterministic clock using the indicated records up to an arbitrary positive affine change per trial satisfies this. Proper clocks using other information could violate it.

## Why both ratios cannot transfer under fixed prices

Give each directed ticket $a\to b$ a positive duration. Give each turn $a\to b\to c$ an arbitrary nonnegative handling time at $b$. Hold each price fixed only on these three grants of the same opening. A common unit is used inside the proposed additive travel account. Readers need no shared time zero or measured conversion between their clocks.

* The reference interval $D_X$ starts with handling at 16 after receipt from 33, followed by $16\to29\to16$.
* The reference interval $D_Y$ starts with handling at 83 after receipt from 56, followed by $83\to110\to147\to110\to83$.

Both reference paths, including every turn, repeat exactly. The two ratio equalities would therefore force $X_{81}=X_{33}$ and $Y_{33}=Y_{52}$ in the travel account.

In the first difference the longer route enters 33 from 52, makes the excursion $33\to52\to79\to108\to81\to54\to33$ and then pays 16. The shorter one turns directly to 16. In the second difference the excursion is $33\to16\to29\to16\to33\to54\to33$, followed by payment to 52 instead of the direct turn to 52. The two prices for turning from 52 at 33 occur with opposite signs. All other common charges cancel, including the handling at the start of each interval. This leaves

$$
 (X_{81}-X_{33})+(Y_{33}-Y_{52})=E>0.
$$

$E$ pays for all 12 flights, the five internal turns of each excursion and the two final turns from 54 at 33. It includes the whole bill for $D_X$ with ten flights and ten turns left over. One difference is at least six times the sum of the minimum flight and minimum turn. Constant prices attain this bound. The contradiction for the ratios is exact.

## How much precision does the test need?

There is no uniform positive margin in the two local ratios over unbounded prices. For any $k\ge0$ take unit flights and unit turns except for the following handling times.

| Incoming, reader, outgoing | Time |
|---|---:|
| 52, 33, 16 | 13 |
| 33, 16, 29 | 21 |
| 110, 147, 110 | $53+k$ |
| 83, 56, 37 | $1+k$ |

Then $X_{81}=X_{33}=D_X=24$ and $Y_{52}=D_Y=60+k$ while $Y_{33}=104+k$. The discrepancy in the second ratio is $44/(60+k)$. A finite precision test needs a bound on the price variation or another interval.

## How much local memory restores equal ratios?

Keep every flight at one. Set all handling times to one except for these six turns.

| Incoming, reader, outgoing | Time |
|---|---:|
| 35, 18, 35 | 13 |
| 52, 33, 16 | 13 |
| 52, 79, 110 | 25 |
| 56, 83, 114 | 129 |
| 16, 29, 16 | 21 |
| 56, 83, 110 | 121 |

On the turn from 35 at 52 toward 33 add 44 only when both entries immediately preceding the receipt at 52 were issues. This happens at receipt 35 on the 52 launch. On the 81 and 33 launches the turn occurs at receipt 36 and those entries include a receipt. This is one binary distinction available in the local book.

Then $X_{81}=X_{33}=D_X=24$ and $Y_{33}=Y_{52}=D_Y=128$. **Constant propagation and this one extra distinction restore both unit ratios.** A turn price alone fails the preceding exact test. The numbers are a compatibility example. They were chosen to satisfy these comparisons. An independent comparison of the handling at 52 from the receipt to the outgoing payment would test the predicted 45 versus 1.

We also checked every issue followed by another receipt of the same observer within one grant. Group intervals by observer and entire ordinary signed word through the returning receipt. Across the three launches on A, B and C there are 298 intervals in 59 groups, counting C as a repeated control. Every group has one duration under this same table. These intervals exclude the initial handling before issue. For the two receipt ratios we added that handling back. This tests equality within groups, without imposing the same tick size on all distinct intervals or assigning dates to earlier funding.

[An additional comparison at 52](BALANCE.md) tests the example even if every wait uses the entire ordinary history.

## Where the control matters

With just launchers 81 and 33, fixed directed turn prices can make all 144 issue-to-next-receipt intervals agree whenever their ordinary signed prefixes match on A and B. Adding 52 is material. B lacks the first comparison because 16 already has credit 82 before release. On B alone all 92 such intervals across the three launchers admit fixed prices. The [reader](turns.py) gives both positive tables. Those tables test only intervals wholly inside a single grant.

This separates a measured timing prediction from an interpretation. The [extra marked receipt](RADAR.md) is established. The data exclude the simultaneous transfer of these two ratios and fixed travel and handling prices. A history-dependent wait, a change of propagation or a clock sensitive to additional records are distinct possibilities. The test by itself cannot select gravity.

Run `python3 -IBS turns.py` in this directory. The native environment repeats all three launches on each opening with `python -IB partners_native.py`.
