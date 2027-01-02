# The quarter case of three-run equality

The [six tests](ATTAIN.md) also apply when $g\ge2$ and $R=1$. Thus at the sharper bound **one quarter**, the same table decides equality. In particular all three-run words with $N>2d$ have probability **strictly** below a quarter. This gives no comparison with the exact single-tick benchmark beyond $2d$.

The constructions carry over verbatim. For necessity suppose the device attains $c=1/4$, with all notation from [the equality proof](ATTAIN.md#necessity). The changes are as follows.

## Strict timing estimates

An exit target exceeding D outside states by at least h with $D<h$ costs strictly less than c, by the conditional [strict first-tick estimate](README.md) beyond twice the dimension. For $N'>2D$ and $0\le\theta<1$ the corresponding [weighted estimate](WEIGHTED.md) is strict too,
$$
 p_{N'}+\theta p_J<M_1(\theta).
$$
Indeed the tangent case is strict since $p_{N'}<1/4$. The intermediate estimate is already strict. In the small-jump case the excess exceeds D, so the simple cycle term a is zero. For $t>0$ use $e^{-2t}M_1(t+\theta)<M_1(\theta)$ since the logarithmic derivative $2/(1+x)$ is strictly below two for $x>0$. For $t=0$ use $\theta<M_1(\theta)$. Thus for an entrance target beyond twice the outside count with $q>1/2$ the bound is strictly below $f_1(q)=1/(4q)$. Immediate entrance gives at most $1-q<1/(4q)$.

For $H>1/2$ the earlier proof now works unchanged. Its entrance estimates are strictly below a quarter, since the reserved silence has probability at least H when included, and both $(1-H)H$ and $(1-H)/e$ are strictly below a quarter.

## Obtaining m distinct states when $H\le1/2$

Choose a maximizing state for each suffix $0^j1^n0^\ell$ with $1\le j\le m$. As before, each has $q=P_s(0)\ge c/B\ge1/2$ and $P_s(0^j1)\ge c/H\ge1/2$. We need m distinct states with the first inequality. For $\ell>m$ we also need
$$
 P_s(0^\ell)\le q-1/2.
$$
This second property follows by incompatibility for every chosen state.

If two choices coincide, let j be the largest repeated index and i the smaller index sharing its state. Starting there, the first 1 occurs at uses $i+1$ and $j+1$ with exactly half the probability each. Follow a positive path of j zeros. The j pre-emission states are distinct, since a repeat would allow more than j zeros. Each has $q=1$ except possibly the state after i zeros.

Choose this path through a state after i zeros that gives $0^{j-i}1^n0^\ell$ probability at least c. Indeed the first i zeros are certain, and the average of these probabilities is at least c. Such a state admits the required continuation by zeros, and has $q\ge c/B$. In fact $P_s(0^{j-i}1)\ge c/H\ge 1/2$ there. At the other pre-emission states the first bit is certainly 0. Every state on this path has a first 1 within $j+1\le m+1$ uses almost surely, so each has the needed silence bound when $\ell>m$. Replace the choices for indices 1 through j by these j states. Choices for larger indices are distinct by maximality of j, and cannot occur on this path since they can emit more than j zeros. This proves the selection.

## The trial for B

Stop a maximizing trial for B at the first 0 or on reaching the selected set by ones. There are $u=n+e_0-g$ outside states. For $\ell\le m$ we need only rule out $u<g$, so in that case assume $n>2u$. For $\ell>m$ we have $u<n$ in any case. A first 0 before entrance costs at most a quarter, strictly less if $u<g$.

For entrance into a state with $q>1/2$ the conditional cost is strictly below B.

* For $\ell\le m$ use the strict weighted bound just proved, giving a cost below $1/(4q)\le B$.
* For $\ell>m$ use the [same convex combination](WAITS.md#one-common-bit-and-a-terminal-silence) with v the chance of entering at n and $v\le 1/e$. The bound is $(1-2v)(1-q)+2v/4$. Here $1-q<1/(4q)\le B$ and the first weight is strictly positive. This includes immediate entrance with $v=0$.

For $q=1/2$ we must have $B=1/2$. Conversely, if $B=1/2$, the first 0 before entrance cannot contribute at equality. Every positive-probability entrance must have $q=1/2$, since all conditional bounds are at most B. Indeed at $q=1/2$ an entrance at n requires a 0 and an earlier entrance requires a 1, each costing at most half, and later entrances miss. Every individual entrance history of positive probability must therefore attain that half.

Choose a shortest positive entrance path through j ones. It has $j\le u<n$, with j distinct outside states before entrance. At entrance the next 1 has probability half and must force **all remaining outputs** since the conditional success probability is half. Consequently the next $n-j-1$ states after this 1 on any positive continuation have distinct certain times to the first 0. They lie outside the selected set, whose states can all emit 0. None can occur on the earlier path, since every earlier state can emit a longer string of ones on a successful continuation. This already requires $n-1$ outside states.

If $\ell>m$, the ensuing state emitting $\ell$ certain zeros is also outside by the silence bound, and different from the preceding states which can all emit 1. Thus in either case at least $n-1+e_0$ outside states are necessary, contradicting $u=n+e_0-g$.

We have excluded $B=1/2$ in the cases under consideration. Hence all entrances are strictly below B. For $\ell\le m$ this rules out $u<g$. For $\ell>m$ this forces $u\ge g$, $B=c$ and a certain terminal suffix after each correctly timed first 0 of positive probability, exactly as in [the previous proof](ATTAIN.md). If $\ell\ge m+2$, its destination y cannot be selected since every selected state allows a 1 within $m+1$ uses. Stopping also on entrance to y gives the same two exit targets on $u-1$ states. Both are strictly below a quarter in probability when $u-1<g$. This completes the necessity argument.
