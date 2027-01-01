# P locates one extra payment and predicts H's bill

**2a and 2b · Level 2 and bounded Level 202.** H pays two branches, C and D. P sees H's credit on each direct receipt. These readings distinguish one extra unit at any of five stations from no extra unit on **96 of 96 trials**. P also predicts all **2,016 job prices** measured at H after branch purchases stop. A three-unit control shows why a phase alone cannot measure work in general.

[Native books and bills](bills.json.gz) · [Acquisition](acquire.py) · [Independent replay](check.py)

## One disturbance

Use the [eleven stations](../README.md) with the original opening and absorbing exits. After H's 64th triple of payments, grant one unit to the selected station or leave the release alone. C1 and D1 are the stations next to H. The numbers increase along each branch. Keep the location and the grant record out of P's prediction.

P reads H's credit $r_j$ at direct receipt $j$. Take $r_{j+1}-r_j-1$ at $j=16$ through 42, then at 112 through 138. The [27-sum argument](../README.md#what-p-can-predict) separates the two streams in each strip. Advance the first pair of patterns by the 96 intervening groups. The additional shifts needed to match the second pair locate the disturbance. Every post-grant strip also occurs somewhere on the blank release. P needs the earlier strip and the count between them.

On the continuing release these patterns predict each of H's separate C and D replies over **groups 139–306**. On copies stop both buyers after H's triple number $j$, once for each $j$ from 169 through 189. Let C and D finish with no new units. Use the [existing job](../../purchase/README.md) with no test load. H pays 1,026 times with replies held. Supply one unit only when H cannot make the next payment. The table gives the fresh units required.

| Grant | Shift C, D | At 170 | 173 | 176 | 189 | Cuts saving a grant per cycle |
|---|---|---:|---:|---:|---:|---:|
| None | 0, 0 | 213 | 217 | 220 | 237 | 0 |
| C1 | 1, 0 | 212 | 216 | 220 | 236 | 8/21 |
| C2 | 3, 0 | 213 | 216 | 220 | 236 | 3/21 |
| C3 | 8, 0 | 213 | 217 | 220 | 236 | 1/21 |
| D1 | 0, 1 | 212 | 216 | 219 | 236 | 3/8 |
| D2 | 0, 3 | 213 | 217 | 219 | 237 | 1/8 |

These four cuts distinguish all six cases. No three fixed cuts among the 21 do. All 16 original configurations give the same bills. Copies, cuts and traversals reuse records.

## Predicting the cost

H starts with 1,024 spendable units, pays $3j$ and receives $j$ from P. For each branch let $(n,k)$ be its period and returns per period, $(21,8)$ or $(8,3)$. With measured shift $s$ predict the cleared income from that branch as

$$
R(j,s)=\left\lceil\frac{kj+(ks\bmod n)}{n}\right\rceil .
$$

The bill is $2+2j-R_C-R_D$. The cut ordinal counts from the supplied opening.

### Why a terminal unit gains exactly one payment per cycle

Here is a count for any length $L$ of this path. Every station points first toward H. Its other two doors go to the next station and an exit, or both to exits at the end. Let $q_i$ count external inputs at depth $i$ including H's purchases at depth one. Put $D_0=1$, $D_1=3$, $D_l=3D_{l-1}-D_{l-2}$. The number H receives after complete clearance is

$$
R_L(q)=\left\lceil\frac{\sum_{i=1}^L q_iD_{L-i}}{D_L}\right\rceil.
$$

For one station this counts the first door every three issues. Suppose it holds for the shorter path starting at station two. Write $B(m)$ for that path's return to station one given $m$ inputs from one, in addition to all deeper grants. By induction each further input increases $B$ by at most one.

H gets an $(m+1)$st payment exactly when $q_1+B(m)>3m$. Necessity follows because the first $3m$ issues at one send exactly $m$ inputs down the path. For sufficiency suppose station one stops at $r\le3m$ issues. If it has sent $k$ down the path, $r=q_1+B(k)$ and $m-k\le3m-r$. Hence $q_1+B(m)\le3m$, a contradiction. Substituting the shorter formula gives $\sum_i q_i D_{L-i}>mD_L$, proving the count. [Order independence](../../purchase/README.md#why-the-work-reading-follows) allows overlapping purchases before final clearance.

For $j$ purchases, C's numerator starts at $8j$ and D's at $3j$. One extra unit adds respectively 8, 3 or 1 on C and 3 or 1 on D. These are exactly the residues of $ks$ in the observed single-unit table. As $j$ ranges over one period, $kj$ visits every residue once. A terminal unit therefore saves a grant precisely when $j$ is divisible by the period. At other sites the mean saving differs even for the same added unit. The longer-path formula concerns cleared work only. Recurrence on the continuing release was separately checked for C and D.

## Two ways the inference can fail

* Three units at C1 and three at C3 give identical measured shifts. Both send one unit to C2. C1 also pays H, saving **one more grant at every cut**. Keeping $r_{112}$ resolves the missing whole payment. Let $F(t)$ count the replies through group $t$ by repeating a branch’s measured pre-grant pattern from the opening. The replay subtracts 112 and both predictions $F(111+s)-\lfloor ks/n\rfloor$ from that credit. The residual is one on the C1 triple and zero otherwise. Including it predicts all 672 control bills.
* One unit at C2 and three at C3 give identical **complete payment books and credit histories at both P and H**. They also give the same bills. Neither observer can infer the injected amount from those records.

The price measures work available to H. While the pattern repeats, both buyers keep paying. When they stop, each branch returns at most once on every tested copy before clearing. Continued oscillation without those purchases, rest energy and a proper-time scale remain open.

Run `python3 -IBS check.py` and, with NumPy and a C compiler, `python3 -IBu acquire.py`.
