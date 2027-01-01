# How far the area survey has to reach

**2a and 2b · OPH-15 and OW-26.** Keep the three [internal contact readings](INSIDE.md) at both outlets of 33. Allow arbitrary redistributions of marks with $C=1$, leaving all $C=0$ frequencies unchanged. Hold the mean work volumes at every budget, separately at each outlet. Drop the additional comparison between the collector doors at 7 and 33.

With a common positive weighted average of ordinary midpoint areas and one positive gain, **the least possible largest budget is 38**. This is a fit over the measured settings. It makes no prediction that observers use these weights or that such a work area is proper area. The result concerns distributions of closing records. It does not require every distribution to be realizable by a single funding program.

[Signed books and surveys](budgets.json.gz) · [Exact certificate](thirty_eight.py) · [Volume classes](MIXTURE.md#all-changes-preserving-mean-volumes)

[The passive control](PASSIVE.md) preserves the signed records of all four homes and the volumes but changes the registered internal contact. The fit here uses the registration.

## Which area differences are required?

On the 36 selected marks per outlet, 33 starts the purchase and all three leaves last paid collectors. Each of the twelve closing settings occurs three times. The internal reading on the pair $\{0,j\}$ is the bit $D_j$ that 0 last paid $j$. It is one on twelve marks and zero on 24. With $C=0$ held fixed, the derivative of $H(Y_j\mid C)$ at balance is therefore $\ln 2$ times the derivative of the mean of $D_j$ over the full 108 marks.

At either outlet, [fixing mean volumes](MIXTURE.md#all-changes-preserving-mean-volumes) fixes the mass of each volume class. On restricting to $C=1$, the two outlets together give six singletons, six pairs and two triples. Use the first two settings $x,y$ in digit order from each nonsingleton class. For the sections $j=7,65$ form the two rows
$$
 d_n=\sqrt{B_{n,j}(x)}-\sqrt{B_{n,j}(y)},\qquad
 r=D_j(y)-D_j(x),\qquad B_{n,j}=(24n A_{n,j})^2 .
$$
This gives a column $d_n$ of length 16 for each budget and one target $r$. The third row in each class follows by summing over the three sections. Rotation merely permutes their areas, and the internal bits sum to one. For each triple $L,M,H$ the same leaf rotation takes one member to the next, permuting both the sections and the bits in the same way. Thus these equations also imply the remaining differences within triples.

Consequently stationarity at balance for all the proposed redistributions is equivalent to
$$
 \sum_n z_n d_n=r,\qquad z_n\ge0.
$$
All setting frequencies at balance are positive, so both signs of every within-class variation are available. To recover a weighted average multiply each $z_n$ by $24n\ln 2$, use their sum as the gain and normalize. For any finite redistribution the sum of entropy and gain times mean area then changes by the [binary relative entropy deficit](INSIDE.md#which-variations-does-this-cover).

## A positive fit and a check on all shorter surveys

Let $M$ have columns for the following budgets in order.
$$
 3,5,10,12,17,22,24,25,26,29,31,32,33,34,37,38 .
$$
The solution $z=M^{-1}r$ is positive in every entry. But the last coordinate of $M^{-1}d_n$ is nonpositive for **every** $1\le n<38$. Hence no positive sum with only those smaller budgets reaches $r$. This minimum is about the largest purchase at a single budget. It does not minimize the number of budgets or their total cost.

Here are the exact checks. [Restoring blocks of 18](BUDGETS.md#why-varying-the-budget-cannot-give-stationarity) give the larger budgets from the measured squared ranges. A positive definite radial Gram matrix stays positive definite on adding such a block and rescaling. The columns at multiples of nine below 38 vanish. Column 30 is proportional to column 12 since the only pairs $(B_{12},B_{30})$ entering the rows are $(1823,11759)$ and $(1920,12000)$. For every earlier column belonging to $M$, the last coordinate is zero by definition.

Round the square roots down to multiples of $10^{-16}$. Even for a difference of roots the absolute error is at most $10^{-16}$. The rational inverse of the rounded matrix has maximum absolute row sum below 16,000, proving invertibility of $M$ by the geometric series. For $r$ the rounded solution lies between 6 and 45 with last coordinate above 29. For every remaining $d_n$ through 37 the last coordinate is below $-2/5$. All these solves have rounded maximum norm below 10,000. Substitution in the true system bounds every solution error by
$$
 \frac{16000(1+16\cdot10000)}{10^{16}-16\cdot16000}<0.01 .
$$

## When another observer marks the purchase

Before buying the sixteen budgets independently we predicted that the same calibration would apply when either other leaf marks the purchase. Use the [216-purchase balanced circuit](TRIANGLE.md). Identify the clock leaf, its successor and its predecessor in the cyclic order of 0's doors. Number the two collector doors of each leaf by the steps forward from its door to 0. For each of the six resulting clocks, 12 of its 36 marks have the clock buying and all leaves last paying collectors. The payee at 0 takes each of the three roles four times.

For each clock the whole table of six work ranges at budgets 1 through 18 and the payee role agrees after this translation with the corresponding table for 33. The frequencies are the same after division by the mark count. In particular the volume constraints and the price differences transform together. So the same coefficients, gain and lower bound apply to all six clocks, separately, without a new fit. This does not require arbitrary changes on the six clocks to be independently achievable.

As a check, use matched copies of all 24 closing settings in this comparison. Each buyer purchased each of the sixteen budgets directly, including 38. All 1,536 purchases gave the ranges obtained from the continuing survey by adding restoring blocks and a remainder. This checks the composition of the budgets on the same law. The resulting area average is a calibration on this aperture. [One inward payment](ROTATION.md) defeats any common intrinsic section price if the other stratum can also change at fixed work volumes.

Run `python3 -IBS thirty_eight.py` for the certificate and `python3 -IBS all_clocks.py` for the transfer and [direct purchases](ranges.json.gz). The latter takes `--acquire` with `python3 -IB` in the reference environment to repeat the purchases.
