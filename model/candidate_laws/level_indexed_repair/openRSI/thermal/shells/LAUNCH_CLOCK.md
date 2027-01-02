# What 23 has paid when 40 hears it

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** One more unit at 10 leaves the entire signed books and exchanged marks of 19 and 40 unchanged. On each payment to 40, ask 23 how many units it paid out together. **The first change in size occurs on payment 5.** The location of the payment within its group changes even earlier. These two questions test different clock calibrations.

[Native purchases](extra_ten.json.gz) · [Delayed grants](external.json.gz) · [Exact reader](launch_clock.py) · [Nine payouts](TWO_GAPS.md) · [First receipt gap](FIRST_GAP.md)

## A local comparison

Use command one, zero route and shift, thresholds 113 and 118. After first clearance give $N$ units to 21 and $N$ to 38. O uses this purchase alone. X adds one unit at 10 in the same purchase. Compare like receipt priorities, then repeat in the other priority. Start each book at this cut.

A launch is the completion at 23 of a payout containing a payment to 40. Label it by its **size**, the number of issues in that payout. Observer 23 can also count how many issues **follow** the payment to 40 in the same payout. Call this second reading $d_j$ for launch $j$. Neither requires time resolution inside a payout. By the [local grouping rule](COMMITTED.md#which-stops-are-local), each nonempty intake has at most three receipts. No grant goes to 23. Its next payout spends exactly the intake. Completion occurs when the counts of issues and receipts balance again. The outgoing doors at 23 repeat 40, 10, 38 and only 23 pays 40. Thus each launch corresponds to exactly one receipt at 40, in order. At launch $j$ the issue to 40 has ordinal $3j-2$ and the **receipt count at 23** is

```math
 s_j=3j-2+d_j .
```

Here are the complete words for $N=20r$. Repeat the last block $r-1$ times after the first six launches.

| Preparation | Reading | First six | Each further six |
|---|---|---|---|
| O | size | `112111` | `222111` |
| X | size | `112131` | `112131` |
| O | $d_j$ | `001000` | `101000` |
| X | $d_j$ | `000000` | `000000` |

The third launch in either trial has size two. It pays 40 first in O and last in X. Comparing the sizes alone misses this distinction. Both 19 and 40 can count every debit and use the arriving mark and still miss **both** changes in their [own records](EXTRA_TEN.md#what-each-observer-can-read). Observer 10 knows its own grant.

## What this rules out for a clock

Suppose launch dates in 23's units are affine in $s_j$ with one positive time unit per receipt, and received dates in those units are affine in $j$ with unknown positive slope $a$. This only dates launches and arrivals. It makes no demand on the spacing of individual entries within an intake. The width of the total delivery delay, including handling, in 23's receipt units must be the range of $s_j-aj$. Absolute clock origins cancel.

The table includes the [five later cuts](EXTERNAL.md#what-the-laboratory-varied) at 40 for $N=40,60$. E, M and L denote the two early cuts, two middle cuts and one late cut. All entries hold separately at both priorities.

| Preparation | $d_4$ through $d_{10}$ | Least width | Witness $j$ |
|---|---|---:|---:|
| O or L | `0001010` | 1 | 7 |
| E | `0000010` | 1 | 9 |
| M | `0002010` | 2 | 7 |
| X | `0000000` | 0 | 7 |

For the indicated $j$, subtract the mean of the two neighbouring readings from $s_j$. This difference survives subtraction of any affine function of $j$ and equals the listed width. The range cannot be smaller. The choice $a=3$ attains the width, even over the full list of matched launches. For O and X the same widths follow from the comparison at $j=3$ for **every** $r\ge1$. The minima concern the matched lists. Other paths through the network can add timing constraints. In particular these are different dates from the [six comparisons of fresh advances](TEN_DELAYS.md).

A control using only residues gives a related exclusion. Suppose $k s_j-\ell j$ is constant modulo three on launches 4 through 10. The first increment forces $\ell=0$ modulo three. Outside X, the increment from 8 to 9 forces $k=0$ too. In X every $k$ works with $\ell=0$ but the sampled phase stays constant. Counting issues instead of receipts always gives the same door phase at 40. No physical line frequency follows from either count.

## Why the words continue

The [existing insertion proof](EXTRA_TEN.md) compares two service cuts at 13 and 39 operations, first with 13 and 33 units per donor respectively. The next doors, paying side and remaining balances agree. Both carried counts increase by six. Each donor has spent the maximum on each visit, so equal further funding preserves these prefixes. The rest proceeds with the translated counts.

At 23 the cuts leave 9 receipts and 8 issues versus 27 receipts and 26 issues. Both cuts leave one receipt awaiting payout, with three versus nine launches completed. The reader checks the extra six launches inserted immediately after launch 3. In O they insert sizes `111222` and following counts `000101`. In X they insert `131112` and `000000`. The remaining groups agree, and $18-3\cdot6=0$ preserves every later $d_j$. This proves the table by induction from the checked $N=20$ purchase. The service operations enter only this induction.

For either O word the least **finite** shift agreeing wherever it overlaps is $6r-2$. The last two symbols agree with the first two. Any later occurrence of the first three starts at position 5 modulo six and disagrees by the fifth symbol, with at least five symbols left. The X size word has least shift six for $r\ge2$ and five for $r=1$. Its following count is constant. This distinction, including the first two launches, enters the [timing test](TWO_GAPS.md).

Run `python3 -IBS launch_clock.py` here. The two priorities and $N=40,60,80,100,120$ give 20 native O and X purchases. The comparison with later cuts uses [28 trials](COMMON_WINDOW.md#one-question-in-every-preparation), including eight of those 20. The other multiples of 20 follow from the integer rule within the service domain. The executable has finite storage and counters.
