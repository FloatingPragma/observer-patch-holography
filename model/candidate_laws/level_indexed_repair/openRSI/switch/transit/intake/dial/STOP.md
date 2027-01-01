# Can a return date observer 233’s fourth receipt?

**2a and 2b · bounded 202, seed 1477, q97.** On moved A and B after 18’s credit 57, keep both priorities at 27. Use the [signed books and repeatable directed delays](EDGE.md). The target is $f=[3,4]_{233}/[3,5]_{233}$ to absolute error 0.04. Count receipts from the cut at 233. Times throughout are local elapsed readings expressed in comparable units, allowing a separate origin for each observer. Use $R=[21,22]_{110}$ as a unit of comparison.

**If the choice is between the two [minimum clocks](LAUNCH.md)**, either 149 or 186 can tell them apart with an independent elapsed reading. In both cases $K+Q=100$ in units of $R$, where $K=[3,4]_{233}/R$, $Q=[5,6]_{233}/R$ and $[3,5]_{233}=10R$. The [matched payments](EDGE.md#three-successive-handoffs-through-186) give

$$
f=10-\frac{[12,15]_{186}}{[9,12]_{186}}
 =10-\frac{[19,22]_{149}}{[16,19]_{149}}.
$$

At the two minima the subtracted ratios are $65/7$ and $122/13$, giving $5/7$ and $8/13$. The separation $9/91$ exceeds twice the error. This uses the minimum assumption. In the earlier unmatched control the formula gives $5/7$ even when 233’s direct fraction on A is $2/7$.

## What the actual return measures

233 pays 280 after close 3, reaching 280 at close 2. After close 3 there, 280 pays back to 233 at close 4. Therefore

$$
[3,4]_{233}=[2,3]_{280}+d_{233,280}+d_{280,233}.
$$

The return is present. Its cost in time is missing. The next payment from 233 reaches 186 at close 11. Each of the links from 280 into 233 and from 233 out to 186 occurs just once in these equations. That leaves room for a change in the split between them.

**Even giving every other signed entry a date can leave the answer ambiguous.** The [exact replay](stop.py) constructs two assignments on each of the four books. Their only date difference is 233’s fourth close. Keep every recorded order, repeatable delay within each purchase, equal normalized gaps across A and B within each account, and even one common three-level clock.

| Account | Gaps from 233’s close 2 through 6, in units of $10R/91$ | Fraction | Ratio at 186 |
|---|---|---|---|
| Later fourth close | 221, 65, 26, 845 | $5/7$ | $65/7$ |
| Earlier fourth close | 221, 56, 35, 845 | $8/13$ | $65/7$ |

These reproduce the two candidate **fractions**. The second account has different outer gaps from the second minimum. Both use the same faster clock. Every integer in the table is two modulo three. With period $30R/91$ the [three Fourier sectors](LAUNCH.md#why-an-arbitrary-three-level-clock-obeys-the-bound) therefore give the required next label at all four stops, for each launch. A sector alone cannot tell the difference of three full turns.

To reproduce the assignments, take the strict $m=7$, middle numerator 50 rows of [the delay table](launch.csv). Subtract $99R/200$ from delays into 280 and add it to delays leaving 280. The replay solves the resulting rational equalities and strict orders, reserving room before 233’s fourth close. Its incoming delay is now $199R/200$. Move just that close earlier by $90R/91$, subtract the same from that delay and add it to the outgoing delay to 186. The incoming remainder stays positive. The replay checks every strict order and every delay equality again. There are 9,893 entries and 4,846 payment equations on A, 9,801 and 4,801 on B, at each priority.

## An extra local test

For these two alternatives only, start an independent two-level probe in an equal superposition at 233’s close 3. Let its relative frequency be $91/180$ turns per $R$, equivalently $91/18$ turns over 233’s own interval from 3 to 5. At close 4 the phases would be $65/18$ and $56/18$ turns. They differ by half a turn, giving orthogonal readings in the appropriate basis. The probe, its unwrapped calibration and an undisturbed preparation are additional premises. This would separate the two examples. Continuous timing needs a wider test.

Run `python3 -IBS launch.py` and `python3 -IBS stop.py`. The witness concerns the recorded payments and sector observations on this preparation. A newly timed exchange could add information. No proper-time or gravity calibration follows from the assignments alone.
