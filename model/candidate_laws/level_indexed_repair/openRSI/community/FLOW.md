# How many receipts has A recorded when P pays?

**2a and 2b · [Opening and observers](../../experiments/tidal_shape/reply_area/four/PLAN.md) · [Books](../../experiments/tidal_shape/reply_area/four/books.json.gz) · [Exact reader](flow.py)**

At Level 2, P is 2 and A is 7. On their twentieth P→A payment in the 5,400-unit release, P has received **59** payments in both openings. A receives this payment as **23** with D attached to C and **26** with D attached to A. The two observers can tell which opening they used from this pair of dates alone.

In fact **any one matched payment with P's count at least 59** separates those two attachments on each of the three registered placements, even allowing either inlet priority. It suffices to know the placement, possible contacts, opening hands and where extra funding is allowed. The amount, timing and remaining balance of that funding can all be unknown. This is a deduction from the rule checked on earlier releases.

## The two readings

Record $x$ on P's receipt clock at issue and $y$ on A's receipt clock **including** that arrival. Match originals by direction and ordinal on the link. Both clocks start at zero. The ordinal identifies the payment. The prediction of $y$ uses $x$ and the apparatus alone. A counts receipts from every payer. Counting just P would give the matching ordinal back. The test discards the other payers’ names even when A can identify D directly.

The discrepancy argument draws on [Holroyd and Propp's rotor walks](https://arxiv.org/abs/0904.4507). The [single-unit argument](../../experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/README.md#a-coarser-clock-comparison-that-does-hold) compares receipt counts with grants at clearance and bounds the effect of one moving unit. A batch can leave arbitrarily much of a grant unspent. Already before its first issue, a prediction from the full grant alone can err without bound. Here the two clocks remove that uncertainty together.

## A bound for any amount of funding

Use the ordinary [alternating service](../../RULE.md) on a fixed finite reciprocal chart with three doors per working register and access to a collector from each. Consider the working component of a link $a\to b$. Each register starts with one resident, allowing specified vacancies. Count any initial surplus as funding. Allow arbitrary nonnegative integer deposits at a specified nonempty set $S$ of registers in that component, with the ordinary visits and cyclic hands unchanged. A deposit earns no receipt. The following bounds apply to every finite history under those rules. The native implementation has finite storage limits.

For clock $j$, set $g_j=0$ at collectors and solve

$$
3g_j(u)=\sum_{u\to v}\left([v=j]+g_j(v)\right).
$$

Count all three doors, including repeated exits to a collector. The homogeneous equation has only the zero solution since a maximum or minimum propagates to a collector. The potentials are expected receipt counts from following uniformly chosen doors until collection. Absorption has finite mean since each working site has a finite escape path on this finite chart. In the component both $g_a$ and $g_b$ are positive, including at the target by a reciprocal return.

**Criterion.** One rate $r$ gives bounded $y-rx$ at every matched $a\to b$ payment, uniformly in funding and history length, exactly when

$$
g_b(s)=r g_a(s)\qquad(s\in S).
$$

For one source this fixes the rate. Ratios through an intermediate observer multiply to the direct ratio when the same source is used. The criterion concerns uniformity over all amounts, including arbitrarily large separate deposits at each allowed source.

**Sufficiency.** Put $h=g_b-rg_a$ and

$$
d(u,v)=[v=b]-r[v=a]+h(v)-h(u).
$$

At each register the three values sum to zero. After any number of issues only a partial turn contributes. Two remaining terms sum to the negative of the omitted term. Thus the sum $R$ of $d$ on all payments so far is bounded in absolute value by $\sum_u\max_{u\to v}|d(u,v)|$.

At the end of any half-service let $N_j$ count receipts, $s_u$ be current stock, $\sigma_u\in\{0,1\}$ the initial resident and $F_u$ the cumulative deposits. Summing the potential differences on actual payments gives

$$
N_b-rN_a=R+\sum_u h(u)(F_u+\sigma_u-s_u).
$$

The entire term at every possible source vanishes. Elsewhere let $m_u\le3$ count working inlet slots. There are at most $m_u$ arrivals in a receiving half since each sending hand uses a slot at most once. The next sending half spends all surplus, by induction from the initial stock. Thus $\sigma_u\le s_u\le1+m_u$, including when an initial vacancy has filled. A bound at **every** completed half is

$$
|N_b-rN_a|\le B=
\sum_u\max_{u\to v}|d(u,v)|
+\sum_{u\notin S}(m_u+1-\sigma_u)|h(u)|.
$$

For the half containing a matched payment, $N_a=x$ because the sender receives nothing during service. At most two later arrivals enter the receiver's book in that intake, so $0\le N_b-y\le2$. Hence $-B-2\le y-rx\le B$. The proof uses a service boundary. Neither observer needs to read that boundary, the stocks or a scheduler clock.

**Necessity.** Give $M$ extra units once at $s$ and let the chart clear. This terminates by [collector reachability](../../RULE.md). At clearance all working stocks are at most one. The identity gives $N_b-rN_a=Mh(s)+O(1)$, with a bound independent of $M$. The same calculation for $g_a$ alone gives $N_a=M g_a(s)+O(1)$. Thus $a$ must issue arbitrarily many times as $M$ increases and eventually pays $b$.

Take the last such payment and finish its half. At most two more issues by $a$ can follow before clearance, or the hand would pay $b$ again. Hence at most three further receipts at $a$ are possible by stock balance. This permits at most three more payments from $b$ to $a$, so at most eleven more issues by $b$ and twelve more receipts at $b$. Allow also two later arrivals in the matched intake. The final difference is within $14+3|r|$ of the last matched difference. If $h(s)\ne0$, both grow unbounded in magnitude. This already proves the obstruction with a single batch per history.

## If the funding can move

There is still a sharp interval even when a single rate fails. For a nonempty set of possible sources inside the link's working component, put

$$
 r_-=\min_{s\in S}g_b(s)/g_a(s),\qquad
 r_+=\max_{s\in S}g_b(s)/g_a(s).
$$

Let $B_*(r)$ use the displayed bound $B$ with its second sum extended over all sites. Then **every matched payment** satisfies

$$
 r_- x-B_*(r_-)-2\ \le y\le\ r_+ x+B_*(r_+).
$$

Indeed even at a funded site $s_u\le 1+m_u+F_u$. After the sending half there can be at most $F_u$ units above one, since the last incoming batch had size at most three. Extra deposits increase the available allowance by exactly their size. Thus $F_u+\sigma_u-s_u$ is bounded below by $-(m_u+1-\sigma_u)$ everywhere. For $r_+$ every source has $h\le0$, giving the upper bound. For $r_-$ the signs reverse. Away from the sources the earlier two-sided estimate still applies.

The extreme slopes are necessary by the large single-deposit experiment in the necessity proof. Every intermediate limit can also occur. Give two sources simultaneous batches in proportions tending to a mixture of the two extremes. At the last matched payment the ratio tends to the ratio of the two corresponding weighted sums of potentials, which sweeps the whole interval continuously. The rates are sharp over this funding class. The additive constants can be conservative.

## A small interval on the released paths

Use T–Q–P–A–B–C with D attached to C or A. The shorter feeder omits T. All working sites start occupied. Allow funding anywhere among T and Q. The following integers give the two projections for $a=\mathrm P$, $b=\mathrm A$. Set $r=K/55$ and $H=55h$, zero upstream of P and at collectors.

| D touches | $K$ | $H(P)$ | $H(A)$ | $H(B)$ | $H(C)$ | $H(D)$ |
|---|---:|---:|---:|---:|---:|---:|
| C | 21 | 21 | 8 | 24 | 9 | 3 |
| A | 24 | 24 | 17 | 27 | 9 | 24 |

The reader checks that $55d$ sums to zero at every register. To tighten the bound on $55y-Kx$, take each register's cyclic list of destinations $v_1,v_2,\ldots$ from its opening hand. Reduce its number of issues **before** the matched half modulo three to get $i=0,1,2$. Let $t$ be its number in that half. Allow zero on the receiving lane, zero through $m_u$ on the sending lane and up to three at a sending source. For each possibility take the contribution

$$
\sum_{j=1}^{i+t}55d(u,v_j)
-\sum_{j=i+1}^{i+t}H(v_j)
-55[\text{this register also pays A after P in A's inlet order}].
$$

The middle sum accounts for every excess unit with nonzero potential. Each such sender has just spent its surplus and each such receiver had exactly one before this intake. At P require that the $t$ issues include A and that $i+t\equiv x\pmod3$. P has issued exactly $x$ times by the end of the half since it retains one and receives no grants. Summing separate local minima and maxima gives an interval $[L_K,U_K]$ containing $55y-Kx$. Allowing combinations of phases that never occur can only enlarge it.

At Level 2 in ascending priority with $x=59$, the intervals are $[-24,64]$ and $[-52,109]$. The first gives only $y=23$, the second $25,26,27$. For a shared answer at a given residue of $x$, necessarily $3x\le U_{21}-L_{24}$. Checking the resulting finite range for integer answers, including all four pairs of priority choices, gives the last intersections below.

| Placement | P, A | Largest $x$ with intersecting bands | Shared $y$ there |
|---|---|---:|---:|
| Level 2, C = 33 | 2, 7 | 36 | 14 |
| Bounded 202, C = 5 | 8, 3 | 58 | 22 |
| Bounded 202, C = 138 | 101, 76 | 37 | 14 |

This proves the sufficient threshold 59. An intersection of bounds need not be attainable.

## Check on the signed books

Run `python3 -IBS flow.py` here. The reader checks the archived bytes with the [existing replay](../../experiments/tidal_shape/reply_area/four/read.py), then reads the two stamps directly from P's and A's books. The control keeps the registered priority and applies the other attachment's bounds to the same pair.

| Initial extra funding | Matched payments | With $x\ge59$ | Other attachment excluded |
|---|---:|---:|---:|
| 5,400 at T | 3,652 | 3,424 | 3,566 |
| 1,800 at Q | 3,188 | 2,960 | 3,102 |
| 60 at T | 40 | 0 | 8 |

All **6,880** dates lie in their predicted bands. In 655 cases the integer band gives just one answer. The other bands contain two, three or four integers. All 1,614 payments on the six releases with overlapping trips are included. The 36 records give 18 distinct sequences of date pairs. These comparisons are dependent.

This tests a relation between receipt counts on the supplied contact chart. Uneven gaps and different assignments of physical duration remain possible. Neither a repeating tick duration nor a gravitational clock shift follows from the bounded difference.
