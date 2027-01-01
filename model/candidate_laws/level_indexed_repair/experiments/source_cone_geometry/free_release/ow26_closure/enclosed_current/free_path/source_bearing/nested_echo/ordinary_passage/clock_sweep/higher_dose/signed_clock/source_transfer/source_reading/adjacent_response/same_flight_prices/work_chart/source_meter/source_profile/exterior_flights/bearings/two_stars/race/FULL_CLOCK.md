# What changes when the readers keep their entire past?

**2a and 2b · Level 202, seed 1477 · OPH-09, OW-26 and OW-27.** Keep the earlier signed payments, including the original funding of 97 at 5. At readers 7 and 18 the first pair that rules out a common fixed price table on the three continuing experiments is **54**. With a separate table per opening the bounds are **60, 60 and 65**. All three bounds refer to one increasing conversion after pricing the local entries.

[Complete prefixes](gateway_prefix.json.gz) · [Replay](full_clock.py) · [Native checks](prefix_native.py) · [Longer trains](TRANSFER_CLOCK.md) · [Short runs](TARIFFS.md)

## A comparison that was missing

At every receipt, add the prices of the signed entries through it on that book. Let $X_i$ denote the reading on receipt $i$ at 7 and $Y_j$ the reading on receipt $j$ at 18. An earlier control used only direct comparisons before the twenty funded pairs. A further path in the source experiment changes the answer. The pairs below are home and version, in ticket order.

$$
 (18,83)\to(18,84)\to(35,53)\to(35,54)\to(52,50)\to(52,54)
 \to(33,79)\to(33,80)\to(16,138)\to(16,140)\to(7,161).
$$

Thus $Y_{42}<X_{81}$. The [short test](TARIFFS.md) with $m=231,h=232$ instead predicts 4172 then 4167. In fact $Y_{42}-X_{81}=h-227$, positive throughout that test's passing range. This rules out the whole two-parameter family on the larger record.

For a control, the following two tables each fit the **entire prefix and the twelve short continuations**, including the order of the receipts during the 44 serial purchases. Columns in each triple use gateways 0, 1 and 7. The origin at 7 is zero. Each row gives one set of prices, kept fixed on every opening. Both tables were found with the comparisons visible.

| Origin at 18 | Receipts at 7 | Issues at 7 | Receipts at 18 | Issues at 18 | Gap at least |
|---:|---|---|---|---|---:|
| 473 | 2,2,475 | 2,26,52 | 59,2,31 | 471,2,2 | 2 |
| 241 | 1,1,244 | 1,13,27 | 31,1,17 | 240,1,1 | 1 |

Even the equality of the late optical endpoints is undecided on that short domain. Apply $f(s)=22000(1-\exp(-s/22000))$ to the first table and add $1/2$ at 18 after applying $f$. Both are past half-line conversions with distinct upper endpoints. Through the largest reading, at most 21718, the unshifted derivative is greater than $1/e>1/3$. Each gap of at least two therefore remains positive after either sign of the half-unit difference. This is an alternative for order comparisons. No physical time scale has been measured.

## The first unavoidable failure on continuing grants

Now keep alternating single grants at 7 and 20 without the special intervention at pair 21. Include every earlier payment path. Join each directed issue to the matching receipt by ordinal, retain local order and propagate the latest reachable receipt of each reader. This tests necessary receipt comparisons without imposing any inequality from purchase order alone. The prefix supplies 142 such comparisons on each of the first two openings and 147 on the third. The [train-only calculation](TRANSFER_CLOCK.md) had reset the comparison at its first purchase.

The following prices satisfy every strict receipt comparison through the pair **before** the indicated failure. Each price is positive, so local receipt dates increase too.

| Openings | First impossible pair | Origin at 18 | Receipts at 7 | Issues at 7 | Receipts at 18 | Issues at 18 |
|---|---:|---:|---|---|---|---|
| All together | 54 | 361 | 10,10,339 | 2,39,10 | 68,3,1 | 318,1,11 |
| 3,3,0,0,0 and 4,0,1,0,1 | 60 | 1266 | 5,96,1183 | 40,93,102 | 317,5,71 | 1080,5,6 |
| 4,1,1,0,0 | 65 | 490 | 1,36,428 | 18,1,48 | 75,1,11 | 426,1,11 |

Here are short proofs that no different choice of fixed nonnegative prices lasts longer. Each recorded arrow requires a positive gap, the reading at its end minus the reading at its start.

**All three together.** Use these five inequalities, taking two copies of the fourth.

| Order | Opening |
|---|---|
| $Y_{53}\to X_{95}$ | 4,1,1,0,0 |
| $X_{97}\to Y_{56}$ | 3,3,0,0,0 |
| $X_{174}\to Y_{143}$ | 3,3,0,0,0 |
| $Y_{168}\to X_{195}$ | 3,3,0,0,0 |
| $X_{214}\to Y_{189}$ | 3,3,0,0,0 |

Adding the gaps cancels the origins and every price except the receipt and issue prices of gateway 1 at 18. Both have coefficient $-1$. With the offset 361 in this test the five gaps are $1,1,1,1,-9$. The last inequality, at pair 54, forces the contradiction. Clock readings from distinct preparations are never ordered against each other. The test shares only the calibration, including the relative origin. Letting the relative origin change with preparation drops a premise of this exclusion.

**Openings considered separately.** For the first two openings use the [six comparisons through pair 60](TRANSFER_CLOCK.md#no-other-fixed-prices-can-repair-the-next-comparison). On the third use the following ordered list with respective multipliers $2,1,1,2,1,3,2$.
$$
 Y_{53}\to X_{95},\quad X_{97}\to Y_{56},\quad X_{140}\to Y_{105},
 \quad X_{174}\to Y_{143},\quad Y_{168}\to X_{195},
 \quad Y_{203}\to X_{226},\quad X_{240}\to Y_{218}.
$$
The weighted sum is minus twice the price of a receipt through gateway 0 at 7. The first comparison already occurred before the train. The last one, measured in the extra releases at pair 65, closes the exclusion. The test at pair 80 is still needed when only the paths from the train enter the comparison on this opening.

## What remains open

The exclusions apply to constant prices with a common increasing conversion. [Four groups of comparisons](CURVATURE.md) extend the exclusion to independent quadratic rates. [A clock that remembers two payments](MEMORY.md) passes the order test through pair 302 after refitting. A comparison of signed order supplies no duration or acceleration. The new releases were predicted on the train-only domain. The full-prefix analysis is retrospective.

Run `python3 -IBS full_clock.py`. Use `python3 -IB prefix_native.py` and `python3 -IB eighty_native.py` for the two native checks. All comparisons use the same prepared histories as the linked experiments.
