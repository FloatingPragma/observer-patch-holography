# What does it cost to keep two readings at 40?

**2a · Level-indexed repair v0.1 · Bounded Level 202, seed 1486.** Observers 40 and 19 already have the records. They can retain two binary answers, keep the count behind 40's answer, or also keep 40's next count. For these three reports the minimum dimension of a quantum message with a fixed measurement is **3, 4, 4**. Letting both parties consult an independent shared random seed changes the minimum to **2, 3, 4**. The last distinction survives average total variation error strictly below $1/8$. These numbers describe the information the scorer must reproduce under the stated restrictions.

[The two observers' experiment](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md) · [Acquisition and reader](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/two_readings.py) · [Replay and checks](levels.py)

## What the observers keep

Use the same 288 settings as [the original acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/2d5411bd4ee44ff5a605b0745fad24da015f8750/model/candidate_laws/level_indexed_repair/experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/two_readings.json.gz). The registered sponsors 40 and 19 each count their own receipts. They match the two books of one preparation. Hold fixed the receipt priority, shift $s\in\{0,4,10,17\}$, route and threshold-menu index $j\in\{0,1\}$. That gives 32 comparisons. For each, use the same four preparations and assign equal probability to the two settings in each row of the [preparation menu](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md#can-the-same-detectors-read-either-current-by-itself). They vary the gap at 10 for either single current or the purchase at 8 for both currents. The weights are supplied. No random sampler is inferred from the repair.

Let $K=42+2s$. At 40 write $d,t$ for $K$ minus the reported count from 19 on receipts $K-1,K$ respectively. Set $P=\mathbf1_{d=4}$. At 19 let $Z$ be the count from 40 reported on receipt $K$, minus $K-2$. The digit strings in the table are ordered lists of readings. Each cell gives its **two equiprobable answers**. Every one of the 32 comparisons has this same table.

| Preparation by measured currents | $P,Z$ | $d,Z$ | $d,t,Z$ |
|---|---|---|---|
| Upper alone $(1,0)$ | 10, 11 | 40, 41 | 430, 431 |
| Lower alone $(0,1)$ | 00, 01 | 30, 51 | 330, 531 |
| Together $+$, $(1,1)$ | 00, 10 | 30, 40 | 330, 440 |
| Together $-$, $(1,-1)$ | 01, 11 | 31, 41 | 331, 441 |

For example, at shift zero a reported 37 at 40 on receipt 41 gives $d=5$ and identifies the lower current alone. A 39 also gives $P=0$ but leaves several possibilities. Retaining the next count as well as $Z$ leaves only one ambiguous result, 330. It occurs for the lower current alone and for $+$.

The other 32 settings are a control. Using the blank thresholds $(114,117)$ gives currents $(1,0)$ and $P,Z=1,0$ at both gaps. Treating this as the ordinary upper-alone preparation would fail. The conclusion concerns the specified menu, detector and weighting. The currents alone do not specify an output distribution outside this protocol.

## What the description may use

The input is the preparation row. The receiver sees just one message and makes one measurement. The receiver may know the common controls but gets no additional indication of the row, the actual purchase or the choice between the two members of the row.

* A fixed quantum description uses arbitrary preparations $\rho_i$ on $d_{\rm msg}$ dimensions and one positive operator valued measure $(E_y)_y$ summing to the identity. It predicts $\operatorname{tr}(\rho_i E_y)$. A fixed classical description sends one of $d_{\rm msg}$ symbols to a fixed response rule. Both allow private randomness.
* With a shared seed, before seeing the input draw a common variable independently of the preparation. The sender and receiver can use different preparations and measurements for each value, with the same bound on message dimension. No entanglement assistance, extra register or further communication is allowed.

| Report | Fixed classical | Fixed quantum | Shared seed, classical or quantum |
|---|---:|---:|---:|
| $P,Z$ | 4 | 3 | 2 |
| $d,Z$ | 4 | 4 | 3 |
| $d,t,Z$ | 4 | 4 | 4 |

Sending the row supplies the upper bound four everywhere. With a fixed classical decoder, the positive cells 10, 01, 00, 11 chosen in row order in the binary table need four distinct symbols. A symbol producing two of these cells would force both crossed cells to be positive. No two rows contain both of their chosen outputs. Forgetting information recovers the binary table, so this bound persists.

For the binary quantum description the [three-dimensional construction](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md#what-can-describe-both-answers-on-one-run) uses coordinate vectors indexed by the four outcomes. For outputs $i,j$ in one row use $(e_i-e_j)/\sqrt2$. Compress the four coordinate effects to the common subspace of vectors with zero coordinate sum. Every vector stays in the subspace and the probabilities are unchanged.

To see why two dimensions fail, an effect for 00 must vanish on the upper and $-$ preparations. Their supports span at least two dimensions because their distributions differ. In two dimensions that would make the effect zero, yet 00 occurs. Retaining $d$ adds an exclusive effect for 51. It is nonzero and vanishes on all but the lower preparation. In three dimensions those other three preparations would occupy a common subspace of dimension at most two. Within that subspace the effect for 30 vanishes on the upper and $-$ preparations but has a positive probability for $+$. This gives the same contradiction. The last report includes $d,Z$.

## A guessing test with a shared seed

For the conditional table $p_i(y)$ define $W=\sum_y\max_i p_i(y)$. With equal prior on the four rows the best success probability for guessing the row is $W/4$. For a fixed measurement $\rho_i\le I$ gives $\max_i \operatorname{tr}(\rho_i E_y)\le\operatorname{tr} E_y$, hence $W\le d_{\rm msg}$. Convexity preserves the bound when averaging over an independent seed. The observed values are $2,5/2,7/2$ since each distinct output has maximum probability $1/2$.

The matching constructions use a fair bit. Each line below lists the decoder outputs in preparation order. The sender transmits the index of the desired answer in the menu of distinct answers for that seed value.

| Report | Seed 0 | Seed 1 |
|---|---|---|
| $P,Z$ | 11, 00, 00, 11 | 10, 01, 10, 01 |
| $d,Z$ | 40, 30, 30, 31 | 41, 51, 40, 41 |

Define $\epsilon_i$ as total variation from the target in row $i$, half the sum of absolute differences. Use $\bar\epsilon=\sum_i\epsilon_i/4$. A fixed optimal guessing rule on the target loses at most $\bar\epsilon$ on the approximation. Thus for $\bar\epsilon<1/8$ both refined lower bounds survive. The threshold is sharp for each.

* For $d,Z$ replace the lower row by 30, 31. Two symbols with a fair seed now suffice, by menus 41, 30, 30, 41 and 40, 31, 40, 31.
* For $d,t,Z$ replace the lower row by 330, 440. It now equals $+$, so three fixed symbols suffice.

Each change costs $1/2$ on just one row. For the binary report the minimum error with one symbol is $1/2$. Indeed each of the four outcomes occurs in two rows. For a common output law $q$ the average overlap with the four targets is $\frac12\sum_y\min(q_y,1/2)\le1/2$, attained by the uniform law.

## A finite tolerance without a shared seed

For the fixed quantum lower bounds of three on $P,Z$ and four on $d,Z$, a sufficient condition is
$$
 \bar\epsilon<(5-\sqrt{13})/48 .
$$
In particular $1/36$ is allowed. These are bounds for errors in the whole table. There is no independent-sample assumption about the 288 deterministic settings.

Select rows lower, $+$, $-$ and columns 00, 10, 11 in the binary table. Select rows $+$, lower, upper, $-$ and columns 30, 51, 41, 31 for the first refinement. The resulting submatrices are block diagonal. The binary one has one copy of
$$
 \begin{pmatrix}1/2&0\\1/2&1/2\end{pmatrix}
$$
and a singleton $1/2$. The first refinement has two copies.

For any approximating fixed quantum model form a block matrix $M$ on those rows and columns with blocks $\sqrt{\rho_i}\sqrt{E_y}$. Its rank is at most $d_{\rm msg}$ by factoring the stacked square roots of the preparations against the concatenated square roots of the effects. The squared Frobenius norm of each block is its output probability. Erase the blocks at target zeros, changing $M$ by squared Frobenius distance at most $e=\sum_i\epsilon_i$, because each row puts at most its TV error on impossible results. The erased matrix splits as two orthogonal parts.

For each part corresponding to the two by two table above, let $N$ be the scalar two by two matrix of the remaining block norms. The operator norm of that part is at most $\|N\|_{\rm op}$ by the triangle inequality on each block row, while the squared Frobenius norms agree. Hence its squared error to best rank one is at least the smaller eigenvalue of $N^*N$. Both diagonal squares of $N$ are at least $1/2-e$ and the lower off-diagonal square is at most $1/2+e$. Therefore $N^*N-eI$ is positive definite. Its first diagonal is positive and its determinant is at least
$$
 (1/2-2e)^2-e(1/2+e)>0
$$
in the stated range. The singleton part, where present, has squared error to rank zero at least $1/2-e>e$.

The singular values of the two parts form the combined list. Keeping two singular values in the binary case or three in the refined case leaves error greater than $e$ in at least one part, since retaining the needed numbers would require $2+1$ or $2+2$. But $M$ itself was within squared distance $e$. This proves the two lower bounds.

## Scope for [PC-005650](https://openrsi.foundation/openrsi-physics/commons/p/PC-005650/)

That problem tests a setting-independent encoder for a family of photonic instruments and permits classical side information to the decoder. The table here has one measurement with progressively more detail retained. If the encoder knows the preparation label and may pass unrestricted input-dependent classical information, it can send the row and use a one-dimensional quantum message. Even a classical copy of the finest result permits both coarser reports by forgetting digits. This experiment cannot exclude that explanation. A calibrated quantum input and a choice among operations would impose additional comparisons. The message bounds above establish no dimension for a particle, gravitational signal or microscopic state of the repair law.

Run `python3 -IBS levels.py` here. The reader verifies the original archive and the [paired experiment](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/two_readings.py), then checks every group, the dimension constructions and the error controls.
