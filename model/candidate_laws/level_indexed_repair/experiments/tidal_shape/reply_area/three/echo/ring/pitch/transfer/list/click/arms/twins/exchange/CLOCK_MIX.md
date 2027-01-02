# Can one clock per observer explain both directions?

**2a and 2b · Bounded Level 202, seed 1486.** Let 19 and 40 choose independently how much to count each kind of payment. Each keeps the same clock when sending and receiving. On **all 256 histories** the range of total delivery times in at least one comparison exceeds **1% of the receiver's interval** from its first to last notice. This is a lower bound for these clocks. The timing comparison allows fixed flight times with variable waits or uneven turns. The records alone do not separate these.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-weights) · [Exact checks](clock_mix.py) · [Issue windows](MIDDLE.md) · [Preparation](LIMIT.md) · [Books](limit.json.gz)

## What changes when a clock counts both buying and receiving?

Use each sponsor's first news of its peer reaching three receipt thresholds. Reconstruct the **actual** report from matched payments, including any overshoot. Try every sender issue in the [allowed window](MIDDLE.md#allow-every-possible-dispatch). The observed count on the sending side is the number of receipts before that issue. On the receiving side it is the number including the new receipt.

Each sponsor issues through its three doors cyclically, with only the third reaching a working neighbour. It receives through one door, between complete triples. Thus any fixed nonnegative time per door and direction gives dates of the form

    origin + A × complete triples + B × receipts

at these events. A is the sum of the three issue times. A and B cannot both vanish. Each observer can choose its own weights on each history. Fixed offsets for dispatch and receipt cancel within each comparison.

For three dates compute the fraction of the outer interval reached at the middle date. The fraction on a weighted clock lies between the fractions on the two separate counts. Its weight on the receipt fraction is the share of elapsed time due to receipts. If total delay is constant the sender and receiver fractions agree. More generally, multiply their absolute difference by the receiver's outer interval. This gives the distance of the middle delay from a weighted average of the outer delays, hence a lower bound on the range of all three. This argument allows a different constant delay in each direction.

## A short comparison

Take the first notices of **103, 105 and 109**. For example, in setting 20, first priority, grant to 3 and two switches, 40 can dispatch in turns 205 or 206, then 209, then 217. Its reports are 103, 105 and 109. Observer 19 hears on turns 207, 212 and 218 at receipts 105, 108 and 111. The sender reaches at most one third of its interval. The receiver has already passed five elevenths or reached that fraction.

For each history select the direction giving the largest gap between the receiver's lower bound and the sender's upper bound. These intervals allow every weighting, including counting receipts alone.

| Histories | Sender fraction | Receiver fraction |
|---:|---:|---:|
| 96 | 3/11 to 1/3 | 5/11 to 1/2 |
| 96 | 3/11 to 5/12 | 5/11 to 1/2 |
| 32 | 1/6 to 3/11 | 1/3 |
| 32 | 1/6 to 3/11 | 3/11 to 1/3 |

In the first 224 histories the separation is at least 5/132. In the last 32 both clocks can reach 3/11 by counting issues alone. This is a control on the short comparison.

## Why keeping the same clock matters

For the last 32, both short spans cover 11 turns and six receipts. Write L for the sum of the two receipt shares of elapsed time. The sender's turn fraction is at most 3/11 and its receipt fraction is 1/6. The receiver's are 3/11 and 1/3. The separation is at least **(2/33) L**.

Now reverse direction on these same histories and read **70, 79 and 110**. Each span covers 79 turns and 40 receipts. Each receipt share can only decrease because 40/79 is smaller than 6/11. The turn fractions are 17/79 or 19/79 for the sender and 18/79 for the receiver. Both receipt fractions equal 9/40. Counting receipts alone fits this comparison. Counting issues alone misses by 1/79. Adding the receipt contribution can move either fraction by at most 49/3160 times its receipt share.

Consequently the larger discrepancy is at least

    max((2/33) L, 1/79 − (49/3160) L) ≥ 80/7937 > 1/100.

Choosing clocks anew on reversal would lose this conclusion. The thresholds and directions were selected retrospectively. This excludes a constant total delay with fixed additive clocks on the tested histories. Counting receipts alone, with the actual reported count, passes in one direction per trial on thresholds 70 through 110. Clocks whose increments depend on earlier records remain possible.

## If receipts can fall anywhere between issues

There is a separate check on the [four thresholds](MIDDLE.md#which-reports-matter). Suppose only successive working issues are equally spaced on each sponsor's clock. The unknown position of each receipt between two such issues can move the delay range by at most the spread of those positions. With strict order this spread is less than one turn on a finite book. The original one-turn bound therefore still excludes constant delivery, with no uniform positive margin from strict order alone. With actual reports, 96 histories have a two-turn lower bound on a triple before allowing this freedom, leaving more than one turn in those histories. See the [recount](phase_clock.py). If **every** issue is equally spaced, the receipt lies between issue three and the next issue one. The spread is at most one third of a turn, leaving at least two thirds of a receiver turn.

Run `python3 -IBS clock_mix.py` and `python3 -IBS middle.py` here.
