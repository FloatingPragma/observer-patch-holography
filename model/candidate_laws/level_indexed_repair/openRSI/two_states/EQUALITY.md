# Which records attain the two-state bound?

Keep the notation of the [comparison proof](README.md). For every $D\ge5$ the complete list **up to complement** is as follows. Put $h=\lfloor(D-1)/2\rfloor$, $R_h=(01)^h00$, and $S_h=0^{2h}1$.

| Complexity | All records attaining $g_h$ |
|---|---|
| $D=2h+1$ | $S_h$, $S_h0$, $R_h$, $R_h0$ |
| $D=2h+2$ | $0S_h$, $0S_h0$, $1R_h$ |

Thus the two-state comparison has four equality records at each odd complexity in this range and three at each even complexity, before counting complements. Appending a final 0 to $1R_h$ gives a strict loss even though the shorter record itself is optimal.

## Extensions that cost nothing

An optimal device exists by compactness. If a factor already has probability bounded by $g_h$, attaining $g_h$ on the whole record requires every bit outside the factor with certainty. More explicitly, the preceding prefix must be certain and lead only to optimal starts of the factor. Given success on that factor the following prefix must be certain. This describes the possible extensions of $S_h$ and $R_h$ even without fixing the complexity of the extended record.

**The tick $S_h$.** Set $N=2h+1$. For a nonnegative second eigenvalue, the two endpoint bounds $A_N$ and $g_{N-1}$ are both strictly less than $g_h$ by the [constant-run calculation](README.md#constant-runs). For a negative second eigenvalue $-r\lambda$, the upper endpoint gives

$$
L_N=(1-\lambda)\lambda^{N-2}(1+r\lambda)\frac{1-r^{N-1}}{1+r}
\le (1-\lambda)\lambda^{N-2}\le g_{N-2}<g_h.
$$

At the lower endpoint $c L_{N-1}\le\lambda^{N-1}(1-\lambda^2)\le g_h$ with c as in the [tick estimate](README.md#a-tick-and-another-1). Equality therefore requires $s_1=c$, $c=\lambda^2$, $r=1$ and $\lambda^2=h/(h+1)$. These calculations still apply on the boundary. The characteristic recurrence and its endpoint evaluations are polynomial in the eigenvalues before substituting c. A repeated eigenvalue falls in the nonnegative case, and the denominator $1-\lambda+r\lambda$ is positive in the negative case.

Now Q is nonnegative with trace zero, hence has two off-diagonal entries whose product is $\lambda^2$. Since one row sum is $\lambda^2$, the other is 1. The required start is the unique row L of sum $\lambda^2$. The other state H emits 0 into L for sure. On success the final 1 comes from L. There can be at most one certain bit before or after $S_h$, in either case a 0 from H. All four possibilities are attained by sending the 1 to H.

**The alternating record $R_h$.** In the [alternating-run argument](README.md#alternating-runs), $p\le1/4$ gives strict loss for $h\ge2$. Equality requires $p=h/(h+1)$, and each successive 01 must attain p. Its maximizing state H is unique since the second state L gives at most $1/4$. With $h\ge2$, success on 01 sends H back to H for sure, as the next block must start there. This applies to the last block as well. Thus the following 00 must have probability $1-p$ from H. In the notation there, $a-p=1-p$, so H emits 0 with certainty.

Write c for the probability that H moves to L. Then $p=c(1-b)$, where b is the probability of a 0 from L, and the 1 from L always goes to H.

* If $c<1$, the last 00 can end at either H or L by staying at H on its first 0. No certain bit can follow. A certain preparation of H by a preceding bit is possible only when $b=0$, by a 1 from L. No certain bit can prepare L in that case. This gives the extension $1R_h$, attained at $c=p$.
* If $c=1$, we have $b=1-p\in(0,1)$. No certain bit can prepare H. One certain final 0 is possible by sending the 0 from L to H, and this takes the device to L again. This gives $R_h0$.

The bare $R_h$ is attained in both constructions. The suffix criterion gives exactly the complexities in the table. In particular the terminal 00 of $R_h0$ overlaps an earlier 00, while its terminal 000 is unique.

## Why no other factor is needed

At $D=5$ the [fourteen strict bounds](../complexity_five/TWO.md#the-finite-list) force the occurrence of $R_2$ or $S_2$ up to complement. At each even $D=2h+2$ a suffix of complexity $2h+1$ must attain the same bound. The extension argument above then applies. It remains to prove that at odd $D=2h+1\ge7$ every optimizer contains $R_h$ or $S_h$ up to complement.

In the [first-prefix split](README.md#the-first-failed-prediction) the product estimate is strict. The large-index comparison uses a strict lower bound on $g_x$ and every small pair is strict on substitution. All seven exceptional prefixes have strict bounds.

**Alternating first failure.** The low-p or low-q bounds and the estimates for a second equal pair in Y are strict. If the alternating remainder Y contains no 01, then $D\le t-1$, so $h\le m$. Equality requires $h=m$, giving $R_h$ already.

If Y has just one 01, its length is at most four. It occurs in the initial alternating portion of length at least five (including the first zero of the terminal 00), so $D\le t$. Equality requires $h=m+1$ and $t=2m+3$. If Y has two or more copies, equality requires $h=m+2$ and again $t=2m+3$. In either case the initial extra 1 must be certain, so $b=0$. Each of the first m blocks 01 must attain $p=h/(h+1)$, and the following 00 must attain $1-p$. The preceding return argument still works since $m\ge2$, giving $a=1$, $c=p<1$. Both H and L have positive probability after that 00. If Y starts with 1 this uncounted bit cannot be certain. If Y begins with 01 this block cannot attain p. Both contradict equality.

**Constant first failure.** If the only 1 is the tick, a final run longer than m gives strict loss by the [constant-run proof](README.md#constant-runs). Indeed $A_{2q}<g_q$ for $q\ge4$, the negative-eigenvalue exponent $2N-3$ exceeds $2q$, and $q=3$ is among the strict controls. Otherwise the factor $S_h$ occurs.

With another 1 and $m\ge4$, equality requires $h=m-1$, $D=2m-1$ and equality in [estimate (1)](README.md#a-tick-and-another-1). For $n=m-1>2$ the negative-eigenvalue case is strict by convexity and $g_{n/4}^2<g_n$. The nonnegative case requires $z=0$, $\lambda=n/(n+1)$, $u=1$ and $s_1=1$ by the maximizing calculation. The zero row sums are thus 1 and 0. In the corresponding states H and L, H emits 0, staying at H with probability $\lambda$ and moving to L otherwise. State L always emits 1. The isolated tick starts at H and already costs $g_h$, so all other bits must be certain.

If a 1 precedes the run, L must send the 1 to H. After the tick at most one certain 0 is possible, giving complexity at most $m+2$. If the extra 1 is later, it can only come by sending the 1 back to L, allowing a constant continuation of ones, of complexity at most $m+1$ for the whole word. Both are strictly below $2m-1$ for $m\ge4$. This exhausts the cases.

Run `python3 -IBS equality.py`. For $2\le h\le50$ the [replay](equality.py) checks the complexities and exact probabilities on all seven records. Using the device for $1R_h$ on $1R_h0$ gives just $g_h/(h+1)$. The strict bound for every device on this last record follows from the proof above.
