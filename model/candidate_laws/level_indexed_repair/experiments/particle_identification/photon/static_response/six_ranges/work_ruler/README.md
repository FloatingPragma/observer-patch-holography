# Predict a microscopic purchase from fifteen work ranges

**Fifteen pairwise readings predicted what two observers would save on their next jobs.** For one grant released at station 1, the forecast was **8/107 of a grant at station 4** and **21/107 at station 5**, averaged over a restored cycle. In 321 releases the two observers saved **24 and 63 grants**. The complete Level 1 sphere and both collars of the bounded Level 202 mounting gave exactly these results. The forecast was public before either purchase ran. [Frozen forecast](https://github.com/FloatingPragma/observer-patch-holography/blob/cbb76d8a008f76bfa2c33d144e60977b14948554/model/candidate_laws/level_indexed_repair/experiments/particle_identification/photon/static_response/six_ranges/work_ruler/FORECAST.md) · [Observer replay](replay.json)

### How the six observers made the prediction (2a and 2b)

Use the [gravity team's bilateral work ruler](../../../../../source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/README.md) on the [six-station particle experiment](../README.md). Each station buys a series of free one-grant releases. The observers match issues to receipts, continuing until every working door returns to its starting setting. Write $G_{ij}$ for completed three-door turns at $i$ per grant at $j$. The ruler supplies $D_{ij}=G_{ii}+G_{jj}-G_{ij}-G_{ji}$ for each distinct pair. These are squared work ranges in the survey convention. The decoder receives only those fifteen differences. Even after multiplying them all by an undisclosed positive factor, the unit weight of one transfer across an internal contact fixes their scale.

The six inferred fractions lost through the exterior branches are $(2/3,2/3,1,2/3,1,1)$ in station order. On a fresh mounting leave 4 and 5 vacant. After each release at 1, ask each catcher on a separate copy to pay its own ready door. A blank costs two additional grants. Each credit held at the catcher reduces that price to one. The reader checks the refusals, the successful job and its recipient. A full cycle takes 321 releases. On the bounded patch, stations 32674305 and 32676864 bought the jobs. The survey counts and the catcher receipts use local journals and require no elapsed-time standard. [Survey acquisition](acquire.py) · [Price reader](read.py)

| Catchers and release | Forecast per release | Measured savings over a cycle | Discriminating control |
| --- | --- | --- | --- |
| 0 and 3, release at 5 | 3/8 and 1/8 | 3 and 1 in 8 | The catchers screen the returning branches. The same prices are possible with all branches holding. |
| 4 and 5, release at 1 | 8/107 and 21/107 | 24 and 63 in 321 | Removing any one of the three inferred returns changes the forecast. All branches holding would give 3/55 and 8/55. |

The first purchase was [reserved](PLAN.md) before the survey. The forecast showed that this control could not distinguish the proposed return mechanism. We registered the second purchase before taking either set of price measurements. The checked outcomes also reproduce under independent full native acquisition at both Level 202 collar widths.

### Why a range survey can predict absolute work

The prior information is a ring of six unit-weight internal contacts, passive branches that return to their own site, and positive loss at each site. Other working graphs and branches that return through a different site require a separate calibration. [Measured cross-branch counterexample](../../target_work/balanced_sources/exterior/README.md)

Let $L$ be the ring Laplacian and $\ell_i$ the unknown loss at station $i$. Full-turn payment balance gives $G=(L+\mathrm{diag}(\ell))^{-1}$. If the recorded squared ranges have an unknown multiplier $s$, then their centered Gram matrix is $C=-J D_{\rm obs} J/2=sJGJ$ with $J=I-\mathbf1\mathbf1^T/6$. Its inverse on the zero-sum subspace, extended by zero on the constant vector, is
$$
K=\frac{1}{s}\left(L+\mathrm{diag}(\ell)-\frac{\ell\ell^T}{\sum_i\ell_i}\right).
$$
This follows by multiplying on the zero-sum subspace. At distinct non-neighbours, $-K_{ij}=w_iw_j$ with $w_i=\ell_i/\sqrt{s\sum_k\ell_k}$. For neighbouring $j=i+1$, the same product follows from the three non-neighbour products $w_iw_{i+3}$, $w_jw_{i-1}$ and $w_{i+3}w_{i-1}$ by multiplying the first two and dividing by the third. Subtraction on any neighbouring pair now gives $-K_{ij}-w_iw_j=1/s$. Diagonal products follow from either triangle of non-neighbours. Finally $\ell_i=s\sum_j w_iw_j$. All six edges must give the same scale. An added $1/100$ in one squared range fails the check. [Exact decoder](predict.py)

On the new two-catcher opening the two hit fractions $p$ solve $G_{TT}p=G_{Tj}$, with $T$ the two vacant targets and $j$ the source. Harmonic balance away from the targets and the two unit boundary readings give this equation; a whole turn at each working door removes any sampling correction. [Paid first-hit derivation](../../target_work/README.md)

This closes the connection between the bilateral range survey and a separately bought microscopic job on these guides. Both budgets and the contact calibration are explicit. For OW-20 and OW-26, an electric test charge, a physical radius and a prediction for free acceleration still require measurements on their respective preparations.

A [cross-check on the range team’s batched purchases](batch_control/README.md) shows how the restored single-grant calibration changes when an initially vacant neighbour accumulates receipts and pays back during a batch.
