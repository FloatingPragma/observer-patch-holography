# Four neighbours predict two last exits

**2a and 2b · Complete Level 0.** At a cleared opening let $X_i$ say whether register $i$ last paid the collector. For two distinct registers $a,b$ among 32 through 37, four other registers can predict the joint frequency of $X_a=X_b=1$. They count payments on their own links during additional purchases. The prediction holds for **any weighting of the cleared openings**. It uses neither target's last door nor any report from the collector.

For example, to predict the pair at 32 and 33 the witnesses are 25 and 21 beside 32, and 24 and 20 beside 33. Use one resident per worker, with last doors leading to collection. This holds after the stock-four settlement since every worker has paid and any last payment to a worker requires a later issue there. Mark the purchase boundaries by externally supplied clearance. There is no elapsed-time assumption.

## A prediction from two orders

From the cleared opening give one unit to each of the four remaining registers of 32 through 37 and let these purchases clear. Call the result $S$. From copies of $S$ fund $a$ then $b$, and $b$ then $a$, **one unit at a time, clearing after each**.

For each order build a two-by-two matrix $H$, with both rows and columns labelled $a,b$ in that fixed order. In the purchase funded at $i$ the two neighbours $w$ of $j$ record

$$
H_{ij}=[i=j]+\sum_{w\sim j}
\left(\#\text{ issues by }w\text{ to }j-
\#\text{ receipts at }w\text{ from }j\right).
$$

Here $w$ runs over working neighbours only. Stock balance at $j$ says that $H_{ij}$ counts the payments through its unique collector door. Each purchase ends in just one collector payment. Thus $\det H$ scores $+1$ if both sources pay out at their corresponding doors, $-1$ if exchanged, zero otherwise. The sign always follows the source labels even when $b$ buys first.

**Exact prediction.** The two scores average to $X_aX_b$ on every opening. The one-order score alone can be negative. An independent fair choice of order gives the correct expectation without paired copies. Each marginal $p_j=\mathbb E X_j$ can also be read separately as the mean of $H_{jj}$ in the arm where $j$ is funded last.

### Why the two orders work

Together the six grants give one grant per collector door. One complete turn at every worker would settle them by reciprocity. At the first proposed fourth issue anywhere, every worker has paid each inlet at most once. With at most one unit per working inlet and one grant per other door, the proposed sender has no surplus left. Suppose some proposed issues remain unspent at clearance. The unused suffixes balance at every worker, so none goes to collection. Each unfinished worker's last proposed door points to another unfinished worker and equals its last door before the test. This contradicts the assumption that those doors all lead to collection. Thus every worker finishes exactly one turn and all initial last doors return.

In particular the two final purchases together use the same two collector doors in either order, since the earlier four were identical. A register funded last issues at least once. Its final issue pays its own collector door exactly when that purchase ends at that door, proving the marginal rule.

* If both original marks are one, both registers issue in the last two purchases and their final issues use their respective collector doors. Both orders therefore score $+1$.
* If the two doors used are not the marked pair, both scores are zero and the first case is impossible.
* Otherwise at least one original mark is one, because the very last payment uses a marked door. With exactly one mark, funding that register last gives $+1$ and funding the other last gives $-1$.

## Correction to the single-grant prediction

Let $R_{ij}$ be one third of the mean issue count at $j$ after one grant at $i$ on a copy of the **original** cleared opening. Put $M=\mathbb E H$, using equal weights for the orders, and define $\Delta=M-R$. In the same ensemble let

$$
Q=\operatorname{Cov}(H_{aa},H_{bb})-
   \operatorname{Cov}(H_{ab},H_{ba}).
$$

Both covariances compare the four witnesses' answers on the **successive purchases within one order**. Averaging the two determinants retains the order dependence that the determinant of the average can miss. By expanding the expected determinant, the exact answer is

$$
\operatorname{Cov}(X_a,X_b)=
-R_{ab}R_{ba}+
(R_{aa}R_{bb}-p_ap_b)+
\left[\det(R+\Delta)-\det R\right]+Q.
$$

The response change has a direct interpretation. Write $N_j$ for the issue count at $j$ during a single purchase, $d_j$ for its collector door and $r_j$ for its last numbered door. Set $q_j=((r_j-d_j)\bmod3)/3$ with residues $0,1,2$. The collector count is $N_j/3+q_j^{\rm before}-q_j^{\rm after}$ by cyclic service. Thus $\Delta_{ij}$ adds the mean change in issue count divided by three from moving the purchase to its new start, and the mean drop in $q_j$ during it. The witnesses' formula measures their sum without reading the two target hands.

On the uniform rooted-tree table grants preserve the table, giving $\Delta=0$. The mean one-grant response divided by three is the grounded inverse, by the same cancellation of partial turns and payment balance. Its diagonal gives the single-door frequencies and its two-by-two principal minors give the corresponding joint frequencies by the rooted-tree determinant. Hence $Q=0$ too. Stationarity of just the six source grants would cancel $\Delta$ but would not by this argument establish the tree determinant. No such stationarity is required for the two-order prediction.

## On one running bank

Copies are optional for this comparison. Each six-grant block restores every door and every working balance. Run the next block with the opposite order directly on that bank. The book positions and carried labels advance. Neither affects the subsequent payments. No history is erased.

We checked the [four witnesses’ actual marks](continuous.json.gz) on every 512th [stock-four opening](README.md) from index zero, 64 starts. On each running bank use the 15 pairs in lexicographic order. In each block issue one grant at a time with clearance between grants. Start with the four other buyers in increasing order, then fund the pair. Run a second block reversing just the pair. This costs 180 units per bank. The witnesses use the ordinary issue and receipt codes, retaining the supplied grant boundaries. The [reader](witnesses.py) receives no report at either hidden target for the prediction. It checks those reports afterwards.

All 960 joint predictions and both marginals per comparison agree. The score pairs are 500 $(+1,+1)$, 392 $(0,0)$, 38 $(+1,-1)$ and 30 $(-1,+1)$. Reversing service traversal gives identical witness records. The two purchase orders disagree on 68 comparisons, so a single fixed order does not suffice. Run `python3 -IBS witnesses.py` to check the records and `python3 -IB continuous.py` to repeat both traversals.

## Check on both Level 0 panels

The larger check uses deterministic follow-ups computed from the [archived starts](books.gz). The native witness trials above cover a subset. A replay uses the opening doors to generate each delivery. The prediction uses only the two exterior counts per witness and the supplied source and order. The archived marks supply the answers for checking those predictions.

For 32 and 33 on the 32,768 cold starts the exterior measurements predict marginal totals 24,256 and 24,276 and a joint total of **18,204**. The ordinary count prediction has the opposite sign to the observed covariance. In row-major order the two matrices are

$$
R=\frac1{98304}\begin{pmatrix}77365&9033\\9364&77417\end{pmatrix},
\qquad
M=\frac1{65536}\begin{pmatrix}48541&2135\\2077&48729\end{pmatrix}.
$$

In the order of terms in the correction formula the answer is

$$
-0.008753 + 0.071383 - 0.061334 + 0.005847
\simeq +0.007143.
$$

Every pair of scores agrees with the claimed rule on all 15 pairs of readers in each panel, giving **983,040** comparisons. The labels $+$ and $-$ denote $+1$ and $-1$ for the order with the lower index first, then its reversal.

| Starts | $++$ | $+-$ | $-+$ | $00$ |
|---|---:|---:|---:|---:|
| Stock four | 268,945 | 21,190 | 13,117 | 188,268 |
| Sampled uniform trees | 145,730 | 19,966 | 15,652 | 310,172 |

**Controls.** Keeping just one fixed order fails on all the opposite-sign cases. For 32 and 35 on the cold panel alone there are 4,275 cases of $+-$ and 302 of $-+$. Also omit the highest numbered of the four preparatory grants, still averaging the two orders. On every 256th bank starting at index zero, this misses the joint mark on 276 of 1,920 cold comparisons and 291 of 1,920 tree comparisons.

These tests use supplied copies, funding and clearance. The identity makes a statement about shared payment counts. It gives no interpretation of their ticks as proper time.

Run the [replay](order.py) with `python3 -IBS order.py` beside the [archives and original reader](reports.py). It checks the two final purchases using only ordinary crossing counts outside the six registers, then compares with the recorded marks. The replay also evaluates each term of the correction on the first pair.
