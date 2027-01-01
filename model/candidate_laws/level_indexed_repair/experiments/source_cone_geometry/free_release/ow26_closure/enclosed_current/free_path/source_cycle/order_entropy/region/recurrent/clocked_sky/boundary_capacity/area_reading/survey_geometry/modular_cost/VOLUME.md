# Which work readings predict entropy at fixed volume?

**2a and 2b · OPH-15 and OW-26.** Observer 0 and leaves 33, 7 and 65 can predict the entropy slope of their entire list of payment paths from six paired work readings and **one directed circulation**. This uses two matched tables of purchases and issues. At fixed work volume and fixed frequency of short paths there is a strict entropy maximum after adding the signed area swept by the payments with a unique positive coefficient.

The short-path condition matters. Even with both tables fixed, a mixture of measured orders increases both path entropy and the total surface area of the work tetrahedron at **exactly the same volume**. It keeps even the mean number of signed turns fixed. This excludes a positive entropy per unit of that surface on this family. The control tests which measurements could supply the physical stationarity premise.

[Exact reader](volume.py) · [35 native banks](volume.json.gz) · [What individual books miss](OFFSETS.md) · [Separate outlet law](PATHS.md)

[Counting forward turns at 0](FORWARD.md) explains the difference between the two signed sweep coefficients on a comparison with identical directed work.

## Which measurements enter?

Use the [same cleared purchases](PATHS.md#which-readings-are-shared) on the reversed Level 2 aperture, seed 2026. After the six warm-up grants, match issues and receipts by directed edge and ordinal. Count all 51 possible paths, keeping the numbered terminal outlet in the outcome. The reference visits all 54 recurrent openings equally often for each of four buyers. Its probabilities are $q_p=m_p/216$, using the [multiplicities from the independent survey](PATHS.md#predicting-every-reference-count-from-the-work-survey). Use probabilities per **grant** throughout. The earlier calculation conditioned on a single outlet.

For any distribution $w$ on this list, write $\Delta$ for the difference from $q$. Let $H$ be Shannon entropy in nats. For path $p$ let $n_u(p)$ count issues at home $u$, including repeats. Write $b$ for its buyer and $e$ for its terminal outlet. Compare preparations matching two tables at their reference values.

1. Count grants by $b,e$.
2. Count issues by $u,e$.

A smaller comparison [also suffices](#how-much-can-the-observers-pool). The tables are experimental conditions. The clocks and the repair specification alone do not impose them.

From the **same grants** measure the issues at $u$ per grant at $b$, divided by three. Call this $G_{ub}$. At equal buyer totals,
$$
 G_{ub}=\tfrac43\sum_{p\text{ from }b}w_p n_u(p),\qquad
 D_{ij}=G_{ii}+G_{jj}-G_{ij}-G_{ji}.
$$
Use $D$ as squared ranges. This tests a particular calibration. At balance $G$ agrees with the separate survey which repeats 18 grants from just one buyer on a fresh copy. That survey would stay fixed across the treatments. The issues per buyer on the mixed orders can change.

In leaf order $(33,7,65)$ form the Gram matrix $K_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$. Use the Euclidean reconstruction when $K$ is positive definite. Put
$$
 K_*=\tfrac13 I+\tfrac29\mathbf1\mathbf1^\top,\quad
 V=\sqrt{\det K}/6,\quad V_*=\tfrac1{18},\quad
 M=K_*^{-1/2}KK_*^{-1/2},\quad \tau=\operatorname{tr}(M-I).
$$
Stars denote reference readings. For each terminal leaf $C$ let $I,J$ be its successor and predecessor in the indicated cycle of observer 0's issues. Use the directed work comparison
$$
 B_C=G_{C0}+G_{IC}+G_{0I}-G_{I0}-G_{CI}-G_{0C},\qquad B=\sum_C B_C .
$$
The terms involving 0 cancel in $B$. The leaves can therefore read this difference between the two orientations from one another's grants. All three $B_C$ vanish at balance.

Remove 0 from the issuing sequence and count signed turns $s$, scoring $+1$ for successor, $-1$ for predecessor and zero for a repeat. Write $\bar s$ for its mean, with $\bar s_*=1/4$. Each turn sweeps one third of the equilateral reference face about its centroid, with sign. Let $\bar A=\sqrt3\,\bar s/18$. We also test the face remeasured on each preparation.

## The pooled prediction

Write $\ell=\ln(3/2)$, $b_2=\ln 2$. Use the changes in three frequencies
$$
 x=\Delta\Pr(|p|\le2),\qquad y=\Delta\Pr(|p|=1),\qquad
 z=\Delta\Pr(|p|=5,\ \text{buyer is terminal leaf}).
$$
Length counts issues. Then
$$
 x=-\tfrac34\left(\sum_{i<j\ {\rm leaves}}D_{ij}-2\right),\qquad
 \Delta\bar s=\tfrac12 x+\tfrac98 B,
$$
$$
 \boxed{\Delta H+\tfrac38\ell B+\tfrac3{32} b_2\tau+
 \left(\tfrac12\ell+\tfrac{11}{24}b_2\right)x=-D_{\rm KL}(w\Vert q).}
$$
Thus the six paired ranges and the circulation determine the first-order entropy change. At finite displacement the relative entropy gives the exact deficit. To see the volume term put $\eta=2\sqrt3\,\ell$ and $c=\ell/3+11 b_2/24$. Equivalently,
$$
 \Delta H+\eta\,\Delta\bar A+\tfrac3{16}b_2\ln(V/V_*)+c x
 =-D_{\rm KL}(w\Vert q)-\tfrac3{32} b_2(\tau-\ln\det M).
$$
Both deficits are nonnegative. The second is a sum of $\lambda-1-\ln\lambda$ over positive eigenvalues with a positive multiplier. The first vanishes only at $q$, even allowing empty bins. Both are second order near $q$. Consequently at $V=V_*$ and $x=0$, **balance uniquely maximizes $H+\eta\bar A$**. Its first variation vanishes for every differentiable direction with $\delta V=\delta x=0$. The coefficient differs from the one on a list conditioned on a single outlet. Those lists have different allowed variations.

## Why the identities hold

For the full two tables the constraint rows have rank 39 on 51 bins. The reader checks the rank over the rationals. The following twelve independent changes preserve the rows and therefore span all differences. Each line adds the two paths on the left and removes the two on the right, with equal weight. Paths list issuing homes. The column headed ratio divides the product of the two added multiplicities by that of the two removed.

| Change at $C$ | Outlet | Add | Remove | Ratio | Signed turns gained |
|---|---|---|---|---:|---:|
| $X_{C,r}$ | $r=1,2$ | $0C,\ I0J0C$ | $0J0C,\ I0C$ | 3/2 | 2 |
| $Y_C$ | first | $C,\ 0C0I0J0C$ | $0C,\ C0I0J0C$ | 2 | 0 |
| $Z_C$ | first | $I0C,\ C0J0C$ | $I0J0C,\ C0C$ | 2/3 | −3 |

Use the same letters for their amplitudes in probability units. The sums over each kind are respectively $x,y,z$. Thus $\Delta\bar s=2x-3z$. Pairing the difference with $\ln q$ gives $\ell(x-z)+b_2y$. Expand relative entropy to get $\Delta H=-\ell(x-z)-b_2y-D_{\rm KL}$.

For each unit of change the corresponding contribution to $\tfrac34\Delta G$, in the same order, is
$$
 (e_0+e_J)(e_I-e_0)^\top,\quad
 (3e_0+\sum_{i\ {\rm leaves}}e_i)(e_0-e_C)^\top,\quad
 (e_0+e_J)(e_C-e_I)^\top.
$$
Here $e_i$ denotes a coordinate vector. Using $K_*^{-1}=3I-\tfrac23\mathbf1\mathbf1^\top$ gives
$$
 \tau=\sum_i\Delta D_{0i}+\tfrac23\sum_{i<j}\Delta D_{ij}
      =\tfrac49(24y-11x),\quad
 \Delta G_{00}=\tfrac43(3y-x),\quad B=\tfrac43(x-2z).
$$
The sums use leaf indices. Summing the leaf squared ranges gives $2-4x/3$. Substitute these equations and $\ln\det M=2\ln(V/V_*)$ to prove the predictions.

## How much can the observers pool?

Keep equal total grants to each named buyer. Replace each table by totals over the three possible terminal leaves, keeping first and second outlets distinct and recording the buyer or issuer **relative** to the terminal leaf as $0,C,I,J$. To prove sufficiency, average the histogram over the three cyclic relabellings that preserve these roles and the outlet index relative to the door back to 0. This restores both full tables. The reference multiplicities are invariant under the relabelling. So are all the linear statistics in the derivation, including $\tau$, the sum of leaf squared distances, $B$ and the pairing with $\ln q$. Apply the entropy expansion and determinant formula to the **original** distribution and its positive definite $K$. No averaging of entropies or volumes is involved.

The result also works for a face that changes shape. Use the centroid of the three leaves, which can differ from the projection of 0. If $F$ is the measured face area, the mean signed sweep is $F\bar s/3$. At $x=0$ the three squared sides $d_i$ sum to 2. Heron's identity $16 F^2=(\sum d_i)^2-2\sum d_i^2$ gives $F\le F_*=\sqrt3/6$, with a deficit of second order at balance.

To control the sign, nonnegativity of the two bins $I0J0C$ gives $Z_C\le 1/216+X_{C,1}$ and $X_{C,2}\ge-1/216$. At $x=0$, summation gives $z\le6/216$, hence $\bar s\ge1/6$. For pooled tables apply this reasoning after cyclic averaging. Equality occurs for amplitudes $(1,-1,0,2)/216$ at every leaf in the nonnegative histogram set. Realizability of this endpoint as one circuit is separate. The signed sweep on the moving face therefore preserves the strict optimum and first variation at fixed volume and short frequency.

## Can fixed volume alone suffice?

Use equal amplitudes at all three leaves, $(X_{C,1},X_{C,2},Y_C,Z_C)=(x,0,y,z)/3$, and set
$$
 t=1-2x/3,\qquad y=x/3+\tfrac3{32}(t^{-2}-1).
$$
The matrices above give squared leaf sides $2t/3$ and squared spokes $1/(3t^2)+2t/9$. The base area is $F_*t$ and the height $1/(\sqrt3\,t)$, so the volume stays exactly $1/18$. Since $y'(0)=11/24$, the slope of $H+\eta\bar A$ with respect to $x$ is $-c$. Choosing $z=2x/3$ keeps $\bar s$ fixed, so even $H$ alone has slope $-c$.

The total area of the four triangular faces is
$$
 S(t)=F_*t+\tfrac32\sqrt{2/(9t)+t^2/27}.
$$
It increases for $t\ge1$. The square root is the Euclidean norm of $(\sqrt2/(3\sqrt t), t/\sqrt{27})$, convex by the triangle inequality and coordinatewise monotonicity in the positive quadrant. Also $S'(1)=\sqrt3(1/6-1/(3\sqrt7))>0$. Thus **both $H$ and $S$ increase** for small negative $x$ on the constant-turn comparison. No positive multiple of $S$ can restore the maximum. The remeasured centroid sweep also increases on this comparison.

These directions are mixtures of actual orders. For $N=864$ each signed unit change in the reader gives an amplitude of $\pm1/N$. Use the appropriate signed orders with weights $N$ times the absolute amplitudes and allocate the remainder to balance. Mix the frequencies first. The reader checks $x=\pm1/1728$ with $z=0$ and $x=\pm1/3456$ with $z=2x/3$. At $x=-1/3456$ the entropy gain exceeds $0.000089$ nats per grant. The check uses rational bounds $\ell>1/3$, $b_2>1/2$ and $D_{\rm KL}\le\sum_p(w_p-q_p)^2/q_p$ from $\ln u\le u-1$.

## Which readings distinguish the orders?

Each of the 35 schedules runs twice. Observer 0 records 432 receipts per period, each leaf 216. For each nonempty path bin the ratio of the mean return interval to that of its own outlet is 144 divided by the count in the bin. Both intervals are read on that leaf's clock. A schedule uses adjacent changes of buyer order that restore the next doors after the pair. The reader constructs a balanced circuit with the required pairs reserved, then tests both signs of all twelve changes and five combinations.

* One $Z_C$ count at every leaf keeps every range and $G_{00}$ fixed. It changes $B$ by $-8/N$, $\bar s$ by $-9/N$ and the linear entropy term by $3\ell/N$. Its two signs force the stated $\eta$ uniquely. Any area determined by the six ranges alone misses the change.
* The six squared ranges have rank six on the twelve changes. Together with the three $B_C$ they have rank nine, recovering $X_{C,1}+X_{C,2},Y_C,Z_C$ for every $C$. The two $X$ columns per leaf coincide in $G$. Thus the nine readings fix the entire work table by buyer.
* The sum $B$ suffices for the pooled slope. It can miss an individual outlet. In units of one count the reader tests the two combinations $a=(0,0,1,0\,|\,-1,0,-1,-1\,|\,1,0,0,0)$ and $b=(-1,0,-1,-1\,|\,1,0,0,0\,|\,0,0,1,0)$ and their difference. Each group lists $X_1,X_2,Y,Z$ in leaf order. The difference keeps all six ranges, $G_{00}$ and $B$ fixed. The [first outlet at 33](PATHS.md#what-breaks-when-the-buyers-work-may-vary) still has a linear entropy correction of $-(2b_2+\ell/2)/144$ after including its own signed sweep.
* Opposite $Y$ changes at 33 and 7 give $\tau=0$ and a strictly smaller volume. Equality of first variations is weaker than matching volumes.

Run `python3 -IBS volume.py` here for the archived books. Add `--acquire` and omit `-S` in the reference environment to repeat all acquisitions. The checks cover ticket matching, clock intervals, planned buyer orders, probabilities, ranks and exact rational identities. The inequalities and the entropy calculation above are analytic.

**Open comparison.** The experiment supplies the orders and matching conditions. [Changing the association of issues with outlets](OFFSETS.md) tests whether local budgets can enforce the required comparison. For a gravity prediction one still needs a reason for the allowed variations, an identification of the entropy and proper boundary on the same records, and an independent clock or range response to the same source. Neither a proper volume nor a physical strength is assigned by the work calibration here.
