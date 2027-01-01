# What two clock intervals predict about 162 choices

**2a and 2b · OPH-15 and OW-26.** In the [four-grant experiment](OPENNESS.md), allow a different probability of putting 0 first at every one of the 162 starts. Keep the frequencies of the 51 original numbered paths fixed. From its original book and two more receipt intervals, **0 can predict the entire distribution of all four original books**. This is a frequency prediction for the same ensemble. On a single trial even knowing three intervals can leave two books at 33 and 7 possible.

The sum of the two intervals can miss the distinction between ensembles. If the original path frequencies also retain the carried labels and the source, the sum suffices for the **entropy slope** at equal odds. The two separate intervals still give 18 more independent comparisons. Thus recovering the first-order entropy change is strictly easier here than predicting all outcomes.

[Exact inverse and rank checks](orders.py) · [Signed records](openness.json.gz) · [Clock and ceiling](OPENNESS.md)

[A continuing experiment](ROUNDS.md) uses four further purchases and starts the next round without a reset.

## Which observations suffice?

Keep each source and opening at weight $1/162$, with the same single label, cleared payments, books and inquiry at 0 as in [the counting experiment](OPENNESS.md#which-records-fill-the-boundary). The full menu has 324 outcomes. Relative to equal odds write $t_{c,s}$ for the probability transferred from early to late at source $c$ and opening $s$. Each transfer lies between $-1/324$ and $1/324$. Count paths per original trial, four in total. Use the differences of exact frequencies from the reference.

Let $Y$ be 0's original signed book and $g_1,g_2$ its receipt counts on the next two grants there. At least one of the three grants at the source pays 0, so the first entry of $Y$ distinguishes early from late. Group just the late trials by $(Y,g_1,g_2)$.

* There are 144 singletons. The change in group probability gives the corresponding transfer directly.
* There are nine pairs, one per source $c$ and leaf $r$. They differ only in which of the two collection doors at $r$ comes first. The observed change gives the sum of the transfers in that pair. The early observations also coincide within each pair.

To recover the split, first put each sum entirely on the opening with lower door number. Predict the mean counts of nine paths from these provisional weights. Use the **first numbered collection outlet** at $r$ in each case. For $c=r$ count the one-issue path bought there. For $c\ne r$ count the path bought at $c$ through 0 to $r$ and then collection. Match the [numbered issues by link ordinal](PULSE.md).

Increasing the transfer at the higher door and decreasing it equally at the lower changes the corresponding path count by **exactly the increase**, and changes none of the other eight counts. Hence add observed minus predicted to the higher transfer and subtract it from the lower. The reader checks this identity matrix and tests the inverse on each of the 162 coordinates. If the counts are held at reference they are known in advance. Otherwise nine additional rational mean scores are sufficient and necessary to determine every transfer, since the nine differences are independent.

The inquiry by itself has ranks 72, 117, 153 and 162 for zero through three intervals with the original $Y$. Thus a third inquiry removes the need to know any path counts. These results assume fixed start weights, with both possible orders specified. They do not recover unseen starts outside the menu or give a precision guarantee from a random sample.

## A single path decides the missing slope

Take 33 and 7 as the inside $X$. Let $d_x$ count the possible exterior records after appending the first return count, as in [the ceiling calculation](OPENNESS.md). Write $K=\sum_x p_x\ln d_x$. Of the nine undetermined splits after two inquiries, **only one affects $K$**. For source 65 move $t$ of late probability from opening 0002 to 0102, reversing the same movement for early. Doors are in order 0,7,33,65. The original book of 0 is the same between these openings for each order. Both clock intervals are zero.

The two early records at 33 and 7 each have two completions. Late has two at the first opening and four at the second. Thus $K$ gains $t\ln2$. The count per trial of $65,0,7$ through the first collector outlet gains $t$. Even with the source name and every label kept, all paths **without the terminal door number** have unchanged frequencies. This keeps the original directed work table, ranges and work volume fixed.

The reader verifies zero change of $K$ for the other eight splits. Consequently one can use the provisional reconstruction above for $K$ and correct just the residual of that path, with multiplier $\ln2$. At equal odds the entropy slope is the negative of the resulting openness slope. For finite changes the exact correction is $-D_{\rm KL}(p\Vert p^*)$ in $\Delta S=-\Delta K-D_{\rm KL}(p\Vert p^*)$. Each of the three rotated choices of inside passes the same test.

## Charging for the inquiry

Include every additional purchase in the [work survey](VOLUME.md#which-measurements-enter). Use issues at $u$ per grant at $b$, divided by three. The unequal buyer totals matter. With $n$ questions at 0 the fair sample contains $324(1+n)$ grants at 0 and 324 at each leaf. The reader compares the complete additional paths, with their labels, at every start in both orders for each $n=1,\ldots,5$.

1. After four grants the two orders have identical next doors. Both have already labelled 0. Every further path bought there carries that label throughout. Hence **the extra bill is the same in both orders at each start**. The response of every entry of the original work table remains zero whenever it was zero before the inquiries.
2. At equal odds the total work column paid from 0 is multiplied by $1+n$. The other columns stay unchanged. Thus even with the inquiry included, the work per grant at each buyer and the six paired ranges keep their original calibration. This also follows because each fixed earlier sequence permutes the 54 openings. The work volume is still $1/18$. The timing contrast in [the two-clock test](OPENNESS.md#a-clock-event-that-prices-the-missing-correlation) survives this accounting.

There is a separate test **without any additional service**. Use the original trials in [PULSE](PULSE.md) and retain just the ones where all four homes wrote something. This keeps 228 distinct equiprobable records. Count these records once. All eight inside outcomes in the timing contrast have exactly their earlier exterior counts, checked against the complete list. In particular a pair at 33 and 7 with no direct grant at either home identifies 65 as source, so all four homes are active. The entropy slope is again $\ln(6/5)$ per unit of probability transferred in this conditional sample. The early pair with both second outlets loses exactly that unit. Compare the two signed books offline to read its frequency.

This selection **changes** the reference work geometry. Its squared ranges are $11/19$ on spokes and $110/171$ between leaves, with squared volume $565675/180007596$. Each is fixed under the same diagonal exchange. The two references must be kept separate. Neither work survey establishes proper volume.

## Why the sum sometimes suffices

Hold fixed the 141 path frequencies including labels, source and numbered outlets. They impose 99 independent conditions, leaving 63 possible directions. Add the frequency table of $Y$ jointly with the indicated reading.

| Added to $Y$ | Remaining directions | Independent missing coefficients of $\Delta K$ |
|---|---:|---:|
| Nothing | 63 | 4 |
| $g_1$ | 18 | 2 |
| $g_1+g_2$ | 18 | 0 |
| $(g_1,g_2)$ | 0 | 0 |

Here are the exact linear tests behind the table. For any event or count form a row with one entry per start, the late reading minus the early reading. The row times the transfers gives the change in its mean. For the openness rows take the four exponents of 2, 3, 5 and 7 in $d_X$. These primes suffice by the measured count table. The reader eliminates all rows over the rationals. The middle column is 162 minus the rank before adding the four exponent rows. The last is the increase in rank on adding them.

A zero increase makes $\Delta K$ computable for every allowed change. With a positive increase there is a rational vector preserving all supplied rows with at least one exponent change nonzero. Unique prime factorization gives a nonzero logarithmic change. Scaling the vector down makes both signs admissible. For the sum of the two intervals the increase is two if only the 51 numbered paths are fixed, one for the 99 paths retaining the labels, and zero for all 141. Thus it matters which records the investigators have actually matched.

Run `python3 -IBS orders.py` in this directory. [Repeat the native measurements](OPENNESS.md) with `python3 -IB openness.py --acquire`. All entropy conclusions concern the two named inside books. An independent range and area calibration and the physical identification of this region remain open.
