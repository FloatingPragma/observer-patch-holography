# Which pulse rates can continue?

**2b · a count prediction for 131 and 170.** Keep admitting single units at settlement as in [the two continuing histories](FURTHER.md). After many grants at 44, observer 170 must have between 934 and 935 receipts from 135 per thousand receipts at 131 from 170, in the limiting ratio. At 50 the corresponding range is 1,171 to 1,172. The choice of buyer can be detected from the two long records. No duration per grant enters the result.

## The criterion

Work on a fixed finite connected component of the [ordinary service](../../../../../../../../../service.c) with reciprocal working contacts and access to collectors. From a settlement grant one unit at a working buyer, let it settle and repeat. Keep hands and records throughout. Write $A_i$ for receipt $i$ at 131 from 170 and $B_j$ for receipt $j$ at 170 from 135, starting at one after the cut. Assume these contacts exist. Test

$$
 t(A_i)=a+P(i-1)+F(V(A_i)),\qquad t(B_j)=Qj+F(V(B_j)).
$$

Here $P,Q>0$ stay fixed. At any pulse $E$, $V(E)$ lists the signed prefixes reached on the chosen books by local order and matched payments. Include the pulse itself if using its own book. Write $L(E)$ for the sum of their lengths. The **same** correction on both trains must obey
$$
 F(V(E'))-F(V(E))\le C[L(E')-L(E)]\quad(E\prec E')
$$
with a fixed finite nonnegative bound $C$ per new entry, also across trains. This allows arbitrary dependence on contents. An offset and a new correction can be chosen for each finite horizon. On ordered pairs $CL$ attains the largest permitted increase, so it suffices whenever any such correction works.

Let $M$ be the working adjacency on the full component and $G=(3I-M)^{-1}$. For buyers $s_k$ define
$$
 U(n)=\sum_{k=1}^n(PG_{170,s_k}-QG_{135,s_k}).
$$
**Arbitrarily long prefixes can be dated at some uniform finite price if and only if $U(n)$ stays bounded.** Necessity holds even with all books. Sufficiency needs only 135. For one repeated buyer $s$ this forces
$$
 P/Q=G_{135,s}/G_{170,s}.
$$

## Count an arbitrary door

All entries of $G$ are positive by the geometric series for $M/3$. From every starting point there is a positive chance of absorption in a bounded number of steps, uniformly on this finite graph. This argument establishes a matrix identity. Service itself is deterministic.

Give a nonnegative cost $w_{uv}$ to each door, let $c_u$ sum costs at $u$, and put $H=Gc$ with zero collector potential. At a completed payment or settlement after $n$ grants the accumulated issue cost $W$ satisfies
$$
 \left|W-\sum_{k\le n} H_{s_k}\right|\le4\sum_u H_u.
$$
Indeed the three terms $w_{uv}+H_v-H_u$ sum to zero at each worker. Each lies between $-H_u$ and $2H_u$. A partial turn of one or two doors costs at most $2H_u$ in magnitude. The potential differences telescope by stock balance. A filled vacancy stays filled and there is at most one extra mobile unit. The inventory change weighted by $H$ therefore costs at most $2\sum H_u$. The same estimate holds on any segment starting at settlement. The sequence of completed transfers is used only for counting. We add no causal edges between grants.

Take unit cost on the respective sending doors. The two counts differ from $\sum G_{170,s_k}$ and $\sum G_{135,s_k}$ by at most $K_A=4(G\mathbf1)_{170}$ and $K_B=4(G\mathbf1)_{135}$ by symmetry. For the total new signed entries $J(n)$ at settlement take cost two on working doors and one at collectors. Then
$$
 J(n)\le6\sum_{k\le n}(G\mathbf1)_{s_k}+24\sum_u(G\mathbf1)_u.
$$

## Both directions

If $U$ is bounded, at every pulse $|P\#A-Q\#B|\le K$ for a finite $K$ by the count bound. At $B_j\prec A_i$ this gives $Qj-Pi\le K$. At $A_i\prec B_j$ it gives $Qj-Pi\ge-K$. In the second case the reached length at 135 increases by at least one by [direct delivery](FURTHER.md#why-a-mark-suffices-at-170). Thus $a=P+K+1$ and $F=(2K+2)N_{135}$ work throughout.

Conversely choose an integer $q$ so that each working door pays in every block of $q$ grants. It suffices that $q\min_s G_{u,s}>4(G\mathbf1)_u$ at every worker $u$. The total signed length in a fixed number of such blocks is uniformly bounded by the same count argument.

If the diameter is $D$, all records through any block boundary reach every worker within the next $D$ blocks. Follow a shortest path using one payment per block and local order at each step. Thus two comparable pulses within four blocks differ in reached length by at most the entries of $D+4$ blocks. The first few blocks obey the same bound from the cut.

In any four consecutive blocks take a B pulse in the first, A in the second, a return from 131 to 170 in the third and another B in the fourth. Local order at 170 before the issue to 131, then local order at 131 before the return, give $B_j\prec A_i\prec B_{j'}$. If $n$ grants preceded the four blocks then both $Pi-Qj$ and $Pi-Qj'$ differ from $U(n)$ by uniformly bounded amounts. Applying the price bound to both comparisons bounds $|a-P+U(n)|$. Taking $n=0$ bounds even a refitted offset. All block boundaries and hence all $n$ have bounded $U(n)$.

This also distinguishes two schedules with the **same limiting buyer fractions**. At $46/40$ the terms for 44 and 50 have opposite signs. Choosing the next buyer to move $U$ toward zero keeps it bounded. Instead grant 44 a run of length $k$ and then give 50 the nearest whole number of units to bring $U$ back to zero, for $k=1,2,\ldots$. The completed rounds have bounded residual and the longest run is negligible relative to the total, giving the same limiting fractions. But the excursions grow without bound, excluding this calibration.

## Integer check on the bounded 202 opening

Run `python3 -IB rates.py` with the reference environment. The [replay](rates.py) uses the full 6,426 working vertices of [the opening](../../../../../../../../../opening.py), including neighbours absent from the early signed books. Each entry below is $k$ with limiting B/A ratio strictly between $k/10000$ and $(k+1)/10000$.

| Buyer | 0 | 5 | 12 | 14 | 25 | 27 | 29 | 31 | 44 | 46 | 50 | 71 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $k$ | 10378 | 10427 | 10061 | 10846 | 9767 | 10008 | 11033 | 11041 | 9348 | 10599 | 11714 | 10722 |

The intervals are pairwise disjoint and all exclude $46/40$. With $S=10^{13}$ the replay finds integer $z$ with $(3I-M)z\ge(S-e)\mathbf1$, $e<S$. Hence $G\mathbf1\le z/(S-e)$. For either target column a residual bounded by $b$ gives error at most $bG\mathbf1$ on the scaled column. All interval comparisons use integers. No convergence rate for the solver is assumed.

## A finite obstruction with all books

Take buyer 44 alone. Put $g=G_{170,44}$, $h=G_{135,44}$ and $r=h/g$. The replay proves $g>0.393$, $h<0.368$, $K_A<760$, $K_B<720$, $(G\mathbf1)_{44}<213$ and $\max G\mathbf1<233$.

For $i\ge2$ with $A_{i+5}$ present there is some $A_i\prec B_j\prec A_{i+5}$. After the first A, 131 is occupied. The receipts $A_i,A_{i+1},A_{i+2}$ each force an immediate departure before another transfer can intervene. One returns to 170. Between the issues for $A_{i+2}$ and $A_{i+5}$, 170 pays 135 three times. The latter was occupied by the time of $A_2$, since one payment to it occurs between the first two A issues. Those three payments force a return to 170, giving the required B. The matched contacts and local orders certify both comparisons.

At that B pulse the number of A receipts is between $i$ and $i+5$, and the count bound puts $j$ within $K_B+rK_A$ of $r$ times that count. Thus for $P=46,Q=40$,
$$
 |a-P+(P-Qr)i| < E + C [L(A_{i+5})-L(A_i)],\qquad
 E=40(720+760r)+5\cdot46.
$$
Sum over $i=2+5k$, $0\le k<T$. The minimum sum of absolute deviations of an arithmetic progression occurs at a median. The lengths telescope, giving the necessary inequality
$$
 5(46-40r)\lfloor T^2/4\rfloor < ET+C J(n).
$$

At $n=640000$ grants, at least $2+5T$ A pulses occur for $T=50000$. Even replacing $r$ by $368/393$, $J(n)$ by 853,854,192 and $C$ by 26 violates this inequality. **Even every disclosed journal together cannot save those rates at that price.** This is a conservative bound from the finite rule. The [native runs](FURTHER.md) used 256 grants per branch. The mathematical continuation concerns finite prefixes with enough storage. Actual native runs have funding and tape limits. Nothing here excludes a different way to measure elapsed time.
