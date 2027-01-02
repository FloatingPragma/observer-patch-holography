# A report at 38 predicts five later counts at 23

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Observer 38 takes the same 242 payment steps in every active trial. Registering with neighbour 21 leaves the whole journal the same. With neighbour 23 and an active probe at 8, a report predicts another **36 receipts later** and five counts that 23 can check. This matters because two ways of preparing those identical payments put a proposed duration ratio on opposite sides of **6/13**.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=which-neighbour) · [Reader and acquisition](neighbour.py) · [Reports and new signed books](neighbour.json.gz) · [Original preparation](QUESTION.md)

## A forecast on 38's clock

Every third receipt, compare the latest receipt count reported from 23 with twice 38's own count. Write $m$ for the first receipt on which the report is higher. It exceeds twice the count by one. Predict exactly one more excess on this sampling schedule, also by one, on receipt $m+36$.

For example, 38 reads **61 on receipt 30**. The next excess will be **133 on receipt 66**. Here is a separate check. Each time 23 pays 38, let 23 count how many working payments it has already received from 40. Call that number $k$. Match each payment by its ordinal to 38's signed entry, counting issues and receipts from one.

| Entry at 38 | Example entry | Predicted $k$ for $m=30$ |
|---|---:|---:|
| $2m+57$ | 117 | 78 |
| $2m+69$ | 129 | 86 |
| $2m+77$ | 137 | 90 |
| $2m+81$ | 141 | 92 |
| $2m+89$ | 149 | 98 |

For any other $m$ add $4(m-30)/3$ to each predicted count. No worker's grant date enters the reader. The probe setting matters. With no purchase at 8, the fourth count increases by one. With wait 59 the second decreases by one. Observer 38 cannot tell those cases apart at the first excess. The [registered controls and nine-schedule test](PHASE_CLOCK.md) give the first distinguishing reports and a bound that allows unequal cycles at 38.

## The same history can require two different ratios

Use the [two probes](QUESTION.md#what-changed-at-the-source) and keep the choice of probe, route, command and priority fixed. Compare worker shifts $s$ and $s+4$. This moves their purchase thresholds by 12 local receipts. With 23 registered, the first differing report at 38 is on receipt $m=30+3s$ of the earlier preparation. With 21 registered, every entry stays identical.

| Entry at 38 on both copies | $k$ on the earlier preparation | $k$ on the later preparation |
|---|---:|---:|
| $131+6s$ | $87+4s$ | $87+4s$ |
| $141+6s$ | $92+4s$ | $94+4s$ |
| $161+6s$ | $106+4s$ | $106+4s$ |

Suppose in a proposed time comparison that 40 sends working payments at equal intervals and that each of 40→23 and 23→38 has constant total delivery time. Allow different delays on the links and different rates, origins and delays across copies. Use one turn of 40 as the unit within each copy. At 23 each issue to 38 lies strictly between tickets $k$ and $k+1$ from 40. The corresponding receipt date at 38 therefore lies in $(k+C,k+1+C)$ with one unknown offset $C$ per copy. All handling through receipt is included. The wait at 23 before issuing is free within that interval.

On the earlier preparation the first interval at 38 is **less than six** turns and the second **greater than thirteen**. On the later preparation the inequalities reverse. The first interval divided by the second must cross $6/13$. Counting 38's own receipts gives five then ten on both copies. Even an arbitrary clock that preserves just this ratio on identical local books fails the joint test. In particular the [four free workers in the order check](EIGHT.md) cannot all receive locally reproducible ratios across these preparations under those hypotheses.

**There is no positive margin at 6/13.** Both bounds meet there. Allowing even a small spread of turns can remove this three-event exclusion. For example, shorten the turn from ticket $93+4s$ to the next by a fraction $e$ between zero and one on both copies. In units with the common delay offset removed, subtract $4s$ from dates. On the first copy place the three receipts at $87+e/4,93-e/4,106-3e/4$. On the second use $88-e/4,94-3e/4,107-5e/4$. These dates lie strictly in their respective ticket intervals and the two triples differ by a translation. This construction concerns just the three events. Neither constant delivery nor equal turns are readings in the books.

Registering 23 distinguishes the preparations in time to make the forecast. It supplies no independent measurement of either duration. A changing clock conversion, varying delivery or a different record can still matter. No observer has access to a universal time.

## One history also tests a repeated clock

In the first table compare entries 117→129, 129→141 and 137→149, shifting all by $6s$. The ticket differences are 8, 6 and 8. Under the same timing hypotheses the three elapsed intervals are **above seven, below seven, above seven** turns. The last two overlap. The sequence of six signed payments at 38 repeats exactly. Each interval spans two cycles, the last starting at a different point in the cycle.

This excludes fixed time per cycle at both phases. It also excludes a fixed positive increment per cycle at both phases followed at 38 by the [single-interval modular conversion](EIGHT.md#why-different-clock-rates-cannot-rescue-those-prices) while 40 keeps equal turns in the comparison. On a bounded interval the conversion rate as a function of local time rises then falls, or is monotone on the window. For half-lines it is monotone. The integral over a sliding interval of fixed length cannot have a dip. Its derivative is the rate at the end minus that at the start, which can change from positive to negative only as the interval crosses a peak. This argument uses the specific modular rates, without claiming the result for arbitrary quadratic rates.

For a quantitative check let $b=21+s$. From entry 3 to $129+6s$ there are $b$ cycles, then two to $141+6s$. The respective ticket counts are $2,86+4s,92+4s$. At the middle event the observed $k$ exceeds linear interpolation from the endpoints by $2b/(b+2)$. The unknown placement between successive tickets can absorb strictly less than one. If the two observers keep equal cycles in the comparison, the combined delay offsets must therefore span **more than $(b-2)/(b+2)$ turns**, at least a strict $19/23$ bound. With variable link times the offset here means receipt time at 38 minus the interpolated issue time at 40, using the fraction of the interval between arrivals at 23. It is a convex combination of two consecutive first-link delays plus the second-link delay.

**A bound that tolerates clock error.** Keep equal cycles at 38 and allow each turn of 40 to lie in $[1-e,1+e]$ with $0\le e<1$. For the same three entries 3, $129+6s$ and $141+6s$, write $x_i$ for the issue times interpolated as above and $D_i$ for their combined offsets. The first gap in $x$ is greater than $(4b-1)(1-e)$ and the second less than $7(1+e)$ by the bracketing tickets. Equal cycles make the middle receipt the weighted average of the outer two, with weights $2/(b+2)$ and $b/(b+2)$. Hence

$$
\max D_i-\min D_i > \frac{2(4b-1)(1-e)-7b(1+e)}{b+2}
=\frac{b-2-(15b-2)e}{b+2}.
$$

At $e=0.001$ this still exceeds 0.81 turns in every active trial. This stronger result assumes equal cycles at 38. The paired ratio test above did not. Neither gives a lower bound on travel alone when handling is unrestricted.

## What changed in the experiment

* On 112 existing active settings we compared three registrations on copies. The original monitors are 40 and 19. The others are 38 with 21 or with 23. All eight signed books agree across registrations. The reader stores 38's reports and a digest of each expanded journal including the opening. With the original monitors or with 21, each registration gives a single digest on the whole panel.
* The first 112 settings suggested the excess rule. These shifts reuse a repeating payment pattern. They are related tests of the rule across schedules. We predicted the excesses, five later counts and paired ratio split before running **96 new settings** at shifts 2, 6, 7, 11, 10 and 14. Both routes, commands, priorities and probe choices passed. The 128 within-panel comparisons include 64 on the original shifts and 64 on the new ones, with overlaps. The three forecast new shift pairs account for 48. The additional 6→10 comparison also passed. Including 11→15 across panels gives 144 comparisons on these shifts. The follow-up checks every available pair, with the same formula. All registrations were repeated in both traversals.
* Without the unit at 8, the middle count 92 becomes 93 in all 56 original controls. The strict separation disappears. The single-history differences become 8, 7 and 8.
* **A narrower repair to the timing assignment.** Hold the worker shift fixed and change only the probe from 68 to 69. In the direct hold at shift zero, ordinary priority, [the previous assignment](EIGHT.md) gives 21 different durations between identical entries 131 and 133, five versus thirteen at $d=1$. In the revised test 19 dates a third reply on three successive turns eight units later. Relay 8 does likewise when paying 19, counting incoming tickets. After issuing through doors 1, 2, 0 together, 8 also delays issues through doors 1 and 2 in the next intake by eight. Each uses its own past. For both tested delays the six other books and every dated contact from them to 8 or back now match across each of 104 probe pairs. Thus one can reuse the same four worker date assignments within each pair. Changing the worker shift still gives the contradiction above.

Run `python3 -IBS neighbour.py` here. With simulator dependencies `python3 -IB neighbour.py --native` repeats all three registrations and both traversals. The 96 new settings test prediction on the same bounded opening. They give no estimate of variation over independent spheres.
