# When one receipt interval must last longer than two

**2a and 2b · OW-27.** On two releases, 27 and 5 compare four chains of delivered payments. Each sees an interval of its own clock tucked inside another observer’s interval. The roles reverse between releases. If 5 assigns equal durations to the two matching stretches below, **one interval at 27 must outlast two others together**. The records and the clock class fix this inequality. Every ratio above one remains possible.

[With a delivered mark, nine suffice](ADVANCE.md) · [Two senders](PRICES.md) · [Eight preparations](HIDDEN.md) · [Proof reader](history.py) · [Integer tables](history.json)

## The four chains

Use the bounded Level 202 collar, seed 1477, q97, at 18’s receipt 57. Compare B with the original purchase against A with one unit moved from 46 to 14. Use ordinary receipt priority here. Write 27[205] for receipt 205 on 27’s own book. Each arrow follows local order and actual payments matched by directed ordinal. Neither equal transit times nor a shared launch date enter.

| Release | Order that the observers can check |
|---|---|
| Original B | 27[205] → 5[253] → 5[255] → 27[206] |
| Moved A | 5[258] → 27[207] → 27[209] → 5[259] |

The first chain goes out through 46, 71, 100, 77, 50, 31 and 14 and comes back through 14, 31 and 46. The second runs through 12 both ways. In each case the outward chain starts with an issue after the first receipt and the return follows the enclosed receipts. The [check](history.py) verifies these dependencies in the full journals.

For a first clock model assign a positive duration to each interval ending at a receipt. The price depends only on the observer and the last k signed entries through that receipt, including the current entry. Use the available prefix at the start. Count issues in the history. Allow their dates inside an interval to vary in local order. Prices are expressed in comparable units and must transfer between preparations. Each observer can choose its origin separately on each run.

* At 5 the intervals ending at 255 in B and 259 in moved A agree in their last **38** signed entries. They have equal prices for any k up to 38.
* At 27 the intervals ending at 206 in B and 209 in moved A have the same last **ten** entries. With + for hearing and − for paying, the sequence is −44, +12, −46, +46, −12, +12, −44, +44, −46, +46. The preceding entry is **−12 in B and +44 in moved A**.

Let N be the duration from 27[205] to 27[206] on B. Let D run from 27[207] to 27[209] on moved A. For k at most 38,

$$
N > (5[255]-5[254])_B = (5[259]-5[258])_{A,\rm moved} > D .
$$

But for k at most ten, N would equal just the **last** of the two positive intervals making up D. Ten entries therefore fail. This exclusion uses no repetition of flight delays.

The same lower bound holds if every issue and every receipt separately advances the clock by a positive amount. Use just the final issue-to-receipt step at 5 on both sides. In moved A that step already encloses D. In B the final step at 27 encloses the step at 5. With ten entries the final step at 27 would equal the one ending at 209 inside D.

## Eleven suffice in both tests

Keep one table per clock model for the five receivers 3, 5, 7, 25 and 27. Use both A and B, original and moved, with ordinary and reversed priority at 27. There are four distinct payment histories each at 3, 5, 7 and 25, and eight at 27. The test uses their signed contacts. It does not give the table a trial label, initial grant, receipt number or the other observer’s carried mark.

Two conditions are imposed together.

1. Every local order and every issue before its delivery must fit. The checker places the five observers’ readings with local offsets, then inserts all remaining events strictly between their dated predecessors and successors. It verifies all **78,080** entries across the eight books of the network. This constructs a compatible ordering. Only the local differences come from the tables.
2. On the [matched launches](PRICES.md), require equal converted spans between the respective first and second arrivals of a repeated pair at the two receivers. This tests repetition of the issue gap plus the difference of the two transit durations. All **356** equalities hold. This additional assumption is unnecessary for the lower bound.

The receipt table uses 655 positive integer entries and the separate issue and receipt table uses 1,295. These are fitted existence witnesses. The comparisons share records. Eleven is sharp for this family on this panel. It gives no universal memory length for modular flow, and it does not select a physical tick rate.

## Which prediction survives changing the calibration?

For the receipt clock the exact range of N/D is **all real values greater than one**. A strictly ordered witness gives $(N,D)=(344,16)$ in arbitrary units. Two additional tables allow ties and give $(1,1)$ and $(1,0)$. Each respects every weak dependency and the same 356 equalities. The weak tables alone are inadmissible. Add any nonnegative multiples of them to the strict witness. All prices and order gaps remain positive, since the inequalities and the matched comparisons are linear. The first addition approaches ratio one and the second gives arbitrarily large ratios. Together with the strict inequality this proves the whole range.

An origin shift or common unit change preserves this ratio. The competing values would therefore be distinguishable if a second instrument could compare those durations at 27. The smallest check is to read the two spans at 27 against a repeatable local reference and separately test the matched step at 5. A resolved ratio at or below one with the 5 comparison intact would contradict this clock family. No specific redshift or gravitational cause follows from fitting the clocks.

Run **python3 -IBS history.py**. The tables were found by linear feasibility on the recorded comparisons. For each signed history in lexicographic order the file gives a price, followed by the five offsets in reader order for each trial. The replay uses integers throughout, with no optimizer or imposed duration for a simulator visit.
