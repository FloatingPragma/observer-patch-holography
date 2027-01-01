# Three comparisons that survive uncertainty in the preparation

**2a and 2b · OPH-15 and OW-26.** On the [single-grant experiment](OMISSION.md), observers may know nothing about the starting weights on the 54 recurrent openings. If the same weights apply to all arms, **at least one of these three comparisons changes the retained distribution by at least $1/17$ in total variation**. Every pair of such middle deletions can miss the effect.

| Give these grants in order, then erase 0's result | Omit 0 physically |
|---|---|
| 7, 0, 65 | 7, 65 |
| 65, 0, 7 | 65, 7 |
| 65, 0, 33 | 65, 33 |

Use the same Level 2 aperture, seed 2026, reversed priority. Each buyer reports two readings, the [signed turns](PATHS.md) and whether the final payment used the first or second collector outlet at its own terminal leaf. Identify that issue on the leaf's receipt clock and match by directed tickets. The observers compare joint frequencies in the inherited order. They need no common duration scale.

[Integer verification](variation.py) · [Attaining counts and lower bounds](variation.json) · [Earlier native books](omission.json.gz)

## What can be resolved?

For a fixed preparation use the largest distance among the comparisons available. The distance between two reported laws is the sum of the positive probability differences, equivalently the largest absolute probability change over events. The following are **exact minima over preparations**. Each test deletes one result. The final position always passes. All buyers in an order are distinct.

| Tests available | Comparisons excluding the final position | Guaranteed distance | Fractional size |
|---|---:|---:|---:|
| Orders through length two | 12 | 0 | 0% |
| The three listed above | 3 | $1/17$ | 5.88% |
| Orders through length three | 60 | $509/4014$ | 12.68% |
| Orders through length four | 132 | $139/583$ | 23.84% |

The first row supplies one common mixture that passes every two-buyer experiment. For the short menu there are 24 possible three-buyer orders. Each of the 276 pairs of middle deletions agrees exactly on at least six individual openings, as checked directly. Hence three comparisons are minimal within that class.

If the reported law for **each arm** is within $\epsilon$ in total variation of its predicted law, the observed maximum is at least the corresponding table entry minus $2\epsilon$ by the triangle inequality. For the short menu, errors below $1/34$ per arm therefore cannot hide all differences. This is a deterministic error budget. Estimating it from a finite sample requires a sampling model. The same preparation must be used on both sides and across comparisons. A [restoring implementation](OMISSION.md#what-works-for-every-opening) changes the prediction.

## How the bounds are checked

For each test $t$ write $a_t(s),b_t(s)$ for the two outcome tuples read at opening $s$. Choose a nonnegative integer score $h_t$ on tuples bounded by $c_t$. For weights $w_s$ let $D_t$ be the variation distance of the two laws. Then
$$
 \min_s\sum_t [h_t(a_t(s))-h_t(b_t(s))]
 \ \le\ \sum_s w_s\sum_t [h_t(a_t(s))-h_t(b_t(s))]
 \ \le\ \left(\sum_t c_t\right)\max_t D_t .
$$
The last inequality drops negative terms in the difference of the two outcome distributions and bounds each remaining score by its cap. This argument works for every common preparation including point masses.

The [score tables](variation.json) were found with linear optimization after acquisition. In each test the fields are buyer order, position deleted starting at zero, cap and scores by retained tuple. A symbol like `-1b` means one negative turn and use of the second outlet. Missing scores are zero. For the two larger menus repeat each test under the three cyclic rotations of leaves 33, 7, 65. For the short menu use just its three entries with caps 6, 9 and 2.

| Menu | Minimum score difference summed over tests | Maximum | Sum of caps |
|---|---:|---:|---:|
| Three middle deletions | 1 | 11 | 17 |
| Orders through length three | 509 | 509 | 4014 |
| Orders through length four | 3336 | 3336 | 13992 |

Dividing the minimum by the cap sum gives the claimed lower bounds. For the reverse inequalities the file gives 54 counts for each menu in increasing order of the next-door tuples at 0, 7, 33, 65. Normalizing gives a common preparation. The [reader](variation.py) checks its maximum across **every** available comparison, including those assigned no score. In each case the maximum equals the lower bound. These checks use only integers and fractions. No optimizer is needed.

Run `python3 -IBS variation.py` in this directory. The result is a sensitivity bound for the reported payments. It leaves the physical identification of the work triangles and a gravity prediction open.
