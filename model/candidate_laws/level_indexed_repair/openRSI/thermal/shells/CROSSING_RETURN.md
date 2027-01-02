# Which return followed 2901?

**2a and 2b · OW-26 and OW-27.** Observer 3251 records three receipts from 3432, 3434 and 3072. The middle one sometimes comes **before** observer 2901 gets the pulse and sometimes **after**. No reader of 3251's book alone can tell which. Matching payments across observers decides the question exactly. The same records give a test of two proposed ways to assign elapsed time.

[First forecast](CROSSING_RETURN_PLAN.md) · [Signed books](crossing_return.json.gz) · [Replay](crossing_return.py) · [Split forecast](RETURN_SPLIT_PLAN.md) · [New replies](return_split.json.gz) · [Split replay](return_split.py)

## One extra job, 209 ways to fill it

Use [1477 low](LOAD_ECHO.md) on the bounded Level 202 opening at placement zero. Give one each at 2136, 2136 and 3647 with clearance between grants, one each at 1354 and 720 together, then fifteen together at 1475. This fills 206 of the 265 initially vacant seats. On the signed books, follow the next outgoing contacts from each of 6,426 possible donors to the first vacancy or collection. Exactly 209 choices for one more grant fill 4230. Test them all. On separate copies every occupied set agrees and 4230 pays 4027 on demand.

After clearance launch one unit from 2893. No more grants follow. Match each issue to its receipt along this isolated chain. Take the first receipt at 3251 as the start and mark the first following visit to 2901. Count 3251's receipts after the start through its next receipt **after the mark**. Positions below count transfers from 2893, starting at zero. They only index the chain.

| 2901 receipts since low before launch | Donors | Positions at 3251 | Mark at 2901 | Local count and return contact | Transfers to stop |
|---:|---:|---|---:|---|---:|
| 0 | 42 | 6, 16, 78 | 12 | 1 from 3434 | 91 |
| 0 | 3 | 6, 14, 76 | 10 | 1 from 3434 | 89 |
| 1 | 90 | 6, 10, 68 | 12 | 2 from 3072 | 81 |
| 3 | 74 | No visit | — | No interval | 3 |

Every pulse ends at 3422. It visits no other seat vacant after low, including 4230. Both intake priorities and both traversals reproduce the table. Twenty more trials per priority vary the order and detour as in the [first experiment](LOAD_ECHO.md), with the extra grants now **before** the common program. The blank and direct grant at 4230 give one receipt. Giving at 1350, 1852 or both gives two. These controls include preparations with different amounts of work.

## A fixed book and a changing comparison

At fixed priority the full signed book at 3251 agrees across all 209 cases. After low it receives at credits 18, 19 and 20 from 3432, 3434 and 3072, paying 3434, 3072 and 3432 in turn. Its marks and pages stay empty. No donor is 3251. In the 74 misses these exchanges already happened during preparation. The laboratory knows the launch cut and 3251 has no local entry for it.

On the 135 deliveries, any strictly increasing dates assigned to this same book put credit 20 later than 19. A convention using the same units and dates on the same book therefore predicts a longer interval when the mark precedes 20 alone. Even if each trial changes the clock's origin and scale, a clock determined by the book up to those changes must give the same fraction

$$
f=\frac{t_{19}-t_{18}}{t_{20}-t_{18}}.
$$

**A test without synchronized replies.** Compare donors 4230 and 3633. From credit 19 to 20 the entire routes are identical. From 18 to 19 the 4230 route inserts just the loop 3253 → 3436 → 3253 into the 3633 route. If directed transfers including handling have fixed positive durations up to an overall scale per trial, write the two intervals for 3633 as $a,b$ and the loop as $d>0$ in common units. Then

$$
 f_{4230}-f_{3633}=\frac{a+d}{a+b+d}-\frac{a}{a+b}
 =\frac{db}{(a+b+d)(a+b)}>0 .
$$

So the book alone up to scale and these transferable durations cannot both describe this split. This conclusion needs neither equal speeds nor a common time assigned to replies. History-dependent waiting remains possible.

## What would the echo calibration predict?

Test the [echo protocol](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/README.md) on a blank and four donor preparations. Across all delivered trials the gaps use 36 reciprocal contacts. At each of the 26 centres touching at least two, on fresh copies, supply three at the centre. At first intake give each neighbour two more, then on a separate copy only enough to return to the centre. The three replies precede the centre's next issue in opposite orders at opposite priorities. Withhold the first necessary supplement wherever possible and only two replies precede it. All **260 positive tests and 124 controls per priority** agree on both traversals.

To infer durations, assign one effective departure date to the three issues and one return date to the grouped replies. Transfer the directed durations to the untreated pulse within each preparation. These are assumptions. The order test alone gives no such dates. The three round trips at a centre then have equal duration. Shared edges join the centres, so all 36 round trips have one duration per preparation. In each gap the signed path uses each edge equally often in both directions. Adding its round trips therefore predicts the following fractions, even with unequal outward and inward durations.

| Preparation | Transfers in successive gaps | Predicted fraction |
|---|---:|---:|
| Blank or 4230 | 10 and 62 | 5/36 |
| 3633 | 8 and 62 | 4/35 |
| 1350 or 1852 | 4 and 58 | 2/31 |

A constant fraction misses at least one prediction by at least half the range, **83/2232**. If round trips can instead differ by a factor at most $B$ within each preparation, the odds $f/(1-f)$ lie within a factor $B$ of the count odds. Overlap requires $B^2\ge(5/31)/(2/29)=145/62$. This necessary bound allows a different scale per preparation.

An independent local exposure measurement through 18, 19 and 20 could distinguish the predictions. It must not simply count payments or use the donor label. See the [5170 comparison](EXPOSURE_PAIR.md). The pulses here establish order and incoming contact. Even the [identified original](ORIGINAL.md) on a separate placement still needs a calibrated optical path and direction. These records alone establish neither deflection nor gravitational delay, and they give no force on a released mass.

Run `python3 -IBS crossing_return.py` and `python3 -IBS return_split.py` here. With law dependencies, `python3 -IB acquire_load_echo.py --crossing` and `python3 -IB acquire_return_split.py` repeat the [pulse](acquire_load_echo.py) and [echo](acquire_return_split.py) acquisitions and verify the uncompressed archives.
