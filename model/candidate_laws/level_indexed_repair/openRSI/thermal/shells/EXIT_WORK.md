# A launch and the job it leaves can give opposite answers

**2a and 2b · OW-26 and OW-27.** The extra unit bought at 1739 moves to 1350. In the long run a disk centred at 1116 records **about 35 fewer receipts per launch** than one centred at 1580 for launches at the first site. At the second it records **about 13 more**. The sign depends on whether the question concerns the purchase or the job that remains. Equal contact radius also fails to predict how much work a unit can do before its first exit. [Six shifts](SIX_EXITS.md) recover the amount without that assumption.

[Forecast](EXIT_PLAN.md) · [Acquisition](acquire_exit_work.py) · [Signed records](exit_work.json.gz) · [Replay](exit_work.py)

## Before and after payment

Use the bounded Level 202 opening 1477, placement zero, with 265 vacancies. Read the [low books](WORK_LOAD.md) through the first clearance. Then add a single unit on a separate copy per launch. Pair each issue with its receipt by contact, order and mask. Every receipt advances only its recipient's clock. With one surplus there is a single chain. No scheduler durations enter.

| Launch | Additional receipts | Newly filled load | Change in odd weight along the chain |
|---|---:|---:|---:|
| 1739 | 21 | 1350 | −36 to +12 |
| 1574 | 50 | 1350 | 0 to +12 |
| 1350 | 0 | 1350 | +12 to +12 |
| 1852 | 0 | 1852 | −12 to −12 |

For the first two rows, adding these issues to low's gives the original north and inside issue totals at every station respectively. This checks storage and next doors against the simultaneous purchases. The ordered histories can differ. The [outside assay](THIRD_GRANT.md) tests the two private jobs independently. See the [price census](FOURTH_PRICE.md) for conditions under which stored jobs have equal value.

## Two different ways to value the last payment

Compare disks of radius 13 at 1338, 1116 and 1580 in the [contact chart](contact_chart.py). Call them $0,+,-$. Define the even contrast as the central reading minus the mean of the two shifts and the odd contrast as the reading at 1116 less the reading at 1580. The figures above use the [quadratic weight](TRACE_MOMENT.md) in numerator units, before division by 26.

On **separate apparatus copies**, fill every worker with one unit except the 54 vacant stations immediately outside a disk. Launch one extra unit. The first receipt outside terminates its travel. Start with the low doors, carry only their advances, reset the stocks and other registers, and repeat 256 times. The laboratory supplies these interventions. The archive interleaves the signed issues and receipts in chain order. The reader recovers each local sequence, checks the slots, masks and door cycles and rejects any early or late stop.

| Launch | Receipts at 0, +, − in 256 runs each | Limiting even | Limiting odd | Radial even | Radial odd |
|---|---|---:|---:|---:|---:|
| 1739 | 34,526 · 29,229 · 38,261 | 2.9001 | −35.2043 | 3 | −36 |
| 1574 | 43,173 · 42,458 · 42,221 | 3.0397 | 0 | 3 | 0 |
| 1350 | 6,805 · 8,302 · 4,956 | 0.1773 | 12.8664 | 3 | 12 |
| 1852 | 6,998 · 5,421 · 8,654 | 0.1773 | −12.8664 | 3 | −12 |

The raw means passed all three sign forecasts. The residual at 1574 was 237 receipts across 256 runs. The exact limiting zero follows by reflection. At 1350 the limiting odd/even ratio exceeds 72 while the radial ratio is 4. A common conversion cannot reconcile them.

**Stopping at the rim.** Let T vanish on the vacant layer and solve

$$
3T(u)-\sum_{v\sim u}T(v)=3
$$

inside. This has a unique solution by reachability of the rim and the maximum principle. There is no probabilistic choice of doors. For any solution V of the interior equations, including other terminal values, one has

$$
mV(s)=L+\sum_{\text{stops }v} V(v)
 +\sum_{\text{leftover }u\to v}[V(u)-V(v)-1].
$$

Here m launches at s made L payments. Telescope along each chain. At any worker a whole turn cancels from the last sum. Its initial door and the number of issues modulo three suffice. At most two terms per worker remain regardless of m. Thus $L/m$ converges to T for zero terminal values, independently of initial doors. The reader certifies every rounded limit by integer arithmetic. If an approximate table t vanishes outside and its three-door differences lie in $[a,b]$ with $a>0$, then $3t/b\le T\le3t/a$ by comparison.

**Equal value at equal radius.** There are 64 squared radii across the 406 interior positions and their vacant layer. Impose one value per radius. The interior equations have rank 63, certified modulo 1009, with the constant vector in the kernel. The unit offsets at each station sum to zero. Hence $169-r^2$ satisfies every equation and is the **unique** solution vanishing at squared radius 169. No other shape or fitted parameter enters. Its values in the vacant layer are negative. This is a different terminal convention. The reader recovers the radial scores using the payment identity with the recorded stops and incomplete turns. Applying the same identity to the original finite chains with the filled load as stop gives the changes above. This is a consistency check on the pricing, independent of any gravitational signal.

## Eight tests suffice without assigning a price outside

[Follow-up plan](PAIR_PLAN.md) · [Signed records](exit_pairs.json.gz) · [Reader](exit_pairs.py)

Work only inside the central disk. Require invariance under the three rotations and three reflections of its central triangle. These symmetries leave 77 classes, distinguished by the sorted projections onto the three contact directions. Use the equation only where all neighbours are inside. There are 68 distinct independent equations. With the arbitrary common zero removed, **eight** freedoms remain. Each of the first eight equal-radius comparisons below adds one independent equation when its difference is set to zero. Rank 76 forces the same quadratic up to an additive constant throughout the interior. The count is minimal for linear comparisons that determine the entire table under those hypotheses.

| Pair, first minus second | Squared radius | Raw difference across 256 | Limiting difference per launch |
|---|---:|---:|---:|
| 128 and 304 | 156 | 382 | 1.489 |
| 132 and 204 | 147 | 988 | 4.624 |
| 212 and 568 | 144 | 747 | 3.462 |
| 161 and 499 | 169 | −363 | −1.299 |
| 167 and 495 | 133 | 429 | 1.624 |
| 204 and 426 | 147 | 211 | 2.359 |
| 208 and 302 | 129 | 303 | 0.848 |
| 267 and 365 | 91 | 175 | 2.183 |
| 2784 and 1350 | 147 | 1,854 | 6.983 |

Every listed difference would vanish for the radial solution. The zero-terminal instrument fails all eight comparisons even in the limit. At the last pair the fixed 256-trial sign prediction also held. Both priorities and both traversals returned the same counts. The contrast detects the boundary convention in a contact chart. It establishes neither a proper length nor an entropy or area response.

Run `python3 -IBS exit_work.py` and `python3 -IBS exit_pairs.py`. Native repeats use `python3 -IB acquire_exit_work.py` and the same command with `--pairs` in the law environment.
