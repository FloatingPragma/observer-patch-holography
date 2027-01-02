# Can handling hide the extra loop at 3251?

**2b · OW-27.** A separate wait for each incoming contact still leaves the extra loop detectable. If the wait also depends on where the payment goes next, even three observers can lose the difference. Their clocks can test a further prediction in either case.

Use the [1477 low preparation and 209 donors](CROSSING_RETURN.md). On the 135 deliveries from 2893, take two consecutive gaps at each of three observers. At each priority each observer has the same complete signed book across all deliveries. The table counts **transfers**, with no clock calibration.

| Route and example donor | Cases | A · 3251 credits 18–20 | B · 3070 credits 17–19 | C · 2897 credits 15–17 |
|---|---:|---:|---:|---:|
| L · 4230 | 42 | 10, 62 | 72, 6 | 80, 4 |
| M · 3633 | 3 | 8, 62 | 70, 6 | 78, 4 |
| S · 1350 | 90 | 4, 58 | 62, 6 | 70, 4 |

**Timing hypothesis.** Add positive contributions along the chain from each receipt through handling to the next receipt. Use one function across donors at fixed priority, allowing a common rescaling per trial. Each observer's clock reads its gap sums up to its own positive gain, constant over both gaps in that trial. Origins cancel. Write $X=A_1/A_2$, $Y=B_1/B_2$, $Z=C_1/C_2$ for the ratios of the two durations. The fraction used at 3251 is $X/(1+X)$.

## What survives waiting?

Compare all 126 L–M pairs. Allow any positive contribution indexed by sender, destination and the sender's signed counts by contact through the incoming receipt. These counts omit marker labels. Add any nonnegative wait indexed by sender, incoming payer and the ordinal of this receipt **from that payer**. These allow different handling across preparations. For both terms separately the signed books give identical second-gap lists up to permutation. In each first gap L contains every M term plus two. Hence all three ratios strictly increase. At 3253 the extra contact with 3436 in L occurred during preparation in M. The counts match again at issue to 3074, although the latest payer differs.

Allow instead a price per turn (payer, sender, destination). Cancelling common terms leaves three turns in L against one in M.

| L | M |
|---|---|
| 3434 → 3253 → 3436, 3253 → 3436 → 3253, 3436 → 3253 → 3074 | 3434 → 3253 → 3074 |

Thus largest divided by smallest price below **3** forces the same increase. With prices keyed by directed contact and **both endpoints' ordered signed prefixes** immediately before payment, six terms remain against four. The bound becomes **3/2**. Both are sharp. Price the unmatched M keys at the bound, all others at one, and all three L–M splits tie. Raising that price reverses them.

**Control across all donors.** Start at one and add waits of 2 on the M turn above, 6 on 3434 → 3253 → 3434 and 4 on 2901 → 2732 → 2569. Equivalently, on these records trigger the waits by the same incoming payers at the respective senders' credits 23, 24 and 53. All six durations now equal the L counts in every row. This is a local counterexample constructed after inspecting the books.

## A prediction even with ordered histories

For the full prefix hypothesis, the replay matches the outer portions of the intervals term by term as multisets. In common units before applying gains, $B_2,C_2$ are fixed across rows and

$$
B_1+B_2=A_1+A_2+u,\qquad C_1=B_1+B_2+v
$$

with fixed $u,v>0$. Hence $Z=m(1+Y)+n$ with $m=B_2/C_2>0$ and $n=v/C_2>0$. Two different readings of $Y$ paired with $Z$ predict the third $Z$ from its $Y$. For example, unit prices give $Y=(12,35/3,31/3)$. Using $Z_L=20$ and $Z_M=39/2$ predicts $Z_S=35/2$. Tied $Y$ requires tied $Z$.

For L and M only, $A_2$ also agrees. If $Y_i>Y_j$, adding each fixed positive margin dilutes the change, so

$$
\frac{1+X_i}{1+X_j}>\frac{1+Y_i}{1+Y_j}>\frac{Z_i}{Z_j}>1.
$$

Thus a changed split at B forces a change at A even with unrestricted ordered local history costs. Independent clock exposures through these credits would test this implication. The books alone leave the waits open. No optical flight duration or gravitational delay follows yet.

Run **python3 -IBS loop_waits.py** here to [replay](loop_waits.py) the [signed receipts](crossing_return.json.gz) at both priorities. This is a secondary analysis.
