# When does receipt 98 come before receipt 56?

**2b · OPH-09, OW-26 and OW-27 · Level 202, seed 1477.** Give a single unit to 0 or to 16 on two copies of the same preparation. At 18 the signed payment sequence through receipt 56 is identical. At 7 receipt 98 arrives from a different neighbour. The tickets put it **before** receipt 56 when it comes from 0 and **after** receipt 56 when it comes from 16.

[Two signed records](single.json.gz) · [Exact comparison](single.py) · [Native replay](single_native.py) · [Clock controls](MEMORY.md)

## What 7 and 18 can tell

Start from opening B, $(4,1,1,0,0)$ at homes $(5,12,25,35,27)$, on level-indexed repair v0.1. Use the prepared copies **before** any of the alternating grants at 7 and 20. Keep the [earlier signed payments](gateway_prefix.json.gz). At each reader one symbol names direction and local port. Prefix equality here concerns exactly these symbols. Settlement order gives no time coordinate.

| Single grant | First new receipt at 7 | First new receipt at 18 | Required order |
|---|---|---|---|
| At 0 | 98 from 0 | 56 from 35 | $X_{98}\to Y_{56}$ |
| At 16 | 98 from 16 | 56 from 35 | $Y_{56}\to X_{98}$ |

The first 194 symbols at 7 agree. At symbol 195 the two receipts have different senders. The first 112 at 18 agree through its receipt 56. For the grant at 0, the ordered path between the two readings is
$$
7\to16\to29\to16\to33\to52\to35\to56\to83\to56\to37\to58
\to87\to60\to87\to58\to37\to20\to37\to56\to35\to18.
$$
For the grant at 16 it is $18\to35\to52\to33\to16\to7$. Each step matches issue to receipt on the directed link. The next issue follows on the local book. Both native service orders returned the same paths. A search of predicted orders for eight possible donors on the openings selected this pair before the native test.

## What any transferable reading has to do

Fix a rule at each observer assigning a date to a prefix of its payment symbols. Keep the rule, origin, units and conversion at each reader the same across the trials. Allow the two observers completely different rules. Let $X_{98}(u)$ denote the assigned date when the receipt came from $u$. The shared prefix at 18 forces the same assigned $Y_{56}$ in both. Thus
$$
 X_{98}(0)<Y_{56}<X_{98}(16).
$$
This compares predictions under one calibration. The trials remain distinct events. No synchronization between experimental copies is assumed. A rule that only counts issues and receipts, even with arbitrarily long memory of those two kinds, gives the same answer at 7 and fails. For additive indices followed by a fixed increasing conversion at 7 the increment for a receipt from 0 must be smaller than the increment for one from 16 after this particular history. Both follow the same issue to 0. Extra information carried by a signal, or a different prepared origin, could distinguish the inputs at 18 and would require a separate test.

## How the fitted clocks fare

Both controls passed 1,789 comparisons per preparation on the 302 uninterrupted pairs. Each fails on one single grant.

* The [common conversion](replacement.json) with two preceding symbols gives $X_{98}(0)=32619$, $Y_{56}=32556$, $X_{98}(16)=32887$ in index units. It misses the first comparison by 63.
* The [separate conversions](SEPARATE.md) with one preceding symbol use the [same functions](MEMORY.md#one-preceding-entry-with-separate-conversions) with $H=80\,000\,000$ and $D=4\,166\,000\,000$. One price table serves the two A openings and another serves B. The B table gets the grant at 0 right. For the grant at 16 it puts $Y_{56}$ after $X_{98}$. The replay checks both signs with outward rounding.

The following integer controls were fitted **after** adding the two grants. The columns give index readings before a common conversion.

| Fitted domain | $X_{98}(0)$ | $Y_{56}$ | $X_{98}(16)$ |
|---|---:|---:|---:|
| [All three openings and the two grants, two preceding symbols](combined.json) | 32486 | 32501 | 32745 |
| [Opening B and the two grants, one preceding symbol](one_back.json) | 521970 | 525353 | 525378 |

The reader checks every receipt comparison on the indicated domains. The strict ordering is forced within the stated class. These spacings remain undetermined. The comparison gives neither a physical duration nor a gravitational response.

## How much memory suffices if the conversions are free?

Keep one additive price table per observer and separate increasing conversions, fixed across all three preparations and the two single grants. Prices may depend on the current symbol and a specified number of preceding symbols. Require nonnegative increments and strictly increasing receipt readings. **One preceding symbol suffices at 7, with none at 18. Zero at both is impossible.** This is a minimum for representing receipt order in this class. The conversions here may have arbitrary shape. The [additional releases](peer/README.md#how-far-the-earlier-clock-fit-transfers) rule out the receipt count alone at 18 beyond these five histories. A [price for the current symbol at 18](peer/README.md#one-replacement-on-the-49-earlier-runs) still works on the 49 earlier runs.

For the lower bound compare the [uninterrupted experiments](CURVATURE.md). Both A openings require $X_{292}<Y_{278}$ by pair 88. B requires the reverse by pair 87. At 18 the six counts through receipt 278 agree exactly at $(126,71,81,93,92,93)$. At 7 the counts through receipt 292 on B are $(108,91,93,126,126,126)$. Each A has one additional issue through gateway 0 and no other difference in the six totals. With prices depending only on the current symbol this can only move the date at 7 later or leave it unchanged. Both required orders cannot hold.

Here is one fit after seeing all five histories. At 7 sum unit prices with just the following exceptions in the [signed alphabet](MEMORY.md#which-clock). Read the sum $x_i$ directly at each receipt.

| Previous and current symbols | 04 | 05 | 15 | 23 | 24 | 25 | 31 | 42 | 50 | 52 |
|---|---|---|---|---|---|---|---|---|---|---|
| Price | 2 | 6 | 3 | 3 | 2 | 6 | 2 | 2 | 2 | 6 |

At 18 count receipts. To tabulate the conversion, use only the three uninterrupted runs with those prices. For $1\le j\le933$ take $U_j$ to be the smallest $x_i$ with a path $Y_k\to X_i$ for some $k\ge j$ in any of the three runs. If there is no such comparison, take one more than the largest $x_i$ in those runs. Then assign
$$
Y_j=U_j-1+j/1000.
$$
This increases strictly because $U_j$ never decreases. The upper comparisons hold since $j<1000$. The reader checks the lower comparisons and both single grants by integer arithmetic. It finds $347<347.056<348$ for the three dates above. The price search used the new grants, so this agreement is retrospective.

The table at 18 was learned from other readers' comparisons. It supplies an order fit. An independent way to set those intervals and predict a duration is still needed. With the [same conversion at both readers](MEMORY.md), the minimum rises to two preceding entries in the tested class.

## How even could the gaps at 18 be?

Take 7's additive index as the comparison unit. Allow any fixed nonnegative price at 7 for the current symbol and its predecessor, with a separate price for the first symbol. Allow any increasing table $Y_j$ at 18 indexed by receipt number alone. Require one calibration for the five histories above. The bound below refers to these histories. No such table survives adding the two [runs at 33 and 52](peer/README.md#how-far-the-earlier-clock-fit-transfers). Let $m$ and $M$ be the smallest and largest of the 932 steps $Y_{j+1}-Y_j$ from receipt 1 through 933. Then
$$
\frac{M}{m}>\frac{8140}{3643}\approx 2.23442.
$$
An independent calibration giving only a factor of two across those steps would exclude this entire family. It would leave open a clock at 18 that also reads the sender. A further nonlinear change of the comparison scale need not preserve the ratio.

**Lower bound.** The [28 terms](variation.json) give a multiplier, preparation, sign $s$ and receipt numbers $i,j$. Add the indicated positive gaps $s(Y_j-x_i)$ with their multipliers. The origins cancel. Each price at 7 has a nonpositive net coefficient. If $c_k$ is the net coefficient of $Y_k$, the coefficient on step $j$ is $\sum_{k>j} c_k$. The positive step coefficients sum to 3643 and the negative ones to $-8140$. Thus the positive total is at most $3643M-8140m$. The uninterrupted runs alone already force this inequality.

**Sharpness.** Use the prices in the same file at 7, assigning zero to omitted words. Start $Y_j$ at the largest $x_i$ required to precede it, or zero if there is none. Sweep forward from $j=2$ to 933, raising $Y_j$ to at least $Y_{j-1}+3643$. Sweep back from 932 to 1, raising $Y_j$ to at least $Y_{j+1}-8140$. The [reader](single.py) checks every weak order, including both single grants, and the two extreme steps 3643 and 8140. Add a positive multiple of the strict fit from the preceding section to both the prices and the table, using the same multiplier in the same units. All order gaps become strictly positive. As the multiplier tends to zero the ratio tends to $8140/3643$. The limiting fit itself has ties.

Run `python3 -IBS single.py` here. Use `python3 -IB single_native.py` in the reference simulator environment.
