# When the zero cycles meet

**PC-005056.** Use the [autonomous clock model](README.md) with d states. A step emits either bit with an arbitrary joint law for output and successor. Let Q be the kernel of transitions emitting 0. A cycle means a simple directed cycle of its positive entries, including a self-loop. We ask for the largest probability of a first 1 on use N.

**One family.** If every two cycles share a state, the optimum at every $N>d$ is
$$
 \frac{q^q}{(q+1)^{q+1}},\qquad q=\left\lfloor\frac{N-1}{d}\right\rfloor .
$$
This includes clocks with a single state whose deletion leaves no cycle. There need not be one state common to all cycles. The result also applies when every cycle has length strictly above $d/2$. Up to use d the optimum is one.

**Two families on separate states.** Suppose the states can be divided into two sets, possibly empty, with every cycle contained in one set and each two cycles in the same set sharing a state. One-way passages between the sets are allowed. The optimum within this class is
$$
 4/27\qquad (2d<N\le3d).
$$
The same upper bound holds at every $N>2d$. This covers some graphs with disjoint cycles. It leaves open graphs containing three disjoint cycles, as well as graphs containing two disjoint cycles and a third meeting both.

**More separate families.** For any number $r\ge2$ of families satisfying the same separation and intersection rules, the first bound also holds whenever $N>2d$ and each simple cycle has length at most $d/r$. This covers r components of equal size with intersecting cycles in each. For the outcome $4/27$ alone a length cap of $d/7$ suffices for any number of such families. We give a more general criterion below. These are upper bounds for the restricted graphs, with no assertion of attainment under a short-cycle restriction.

**Attainment for the first two results.** For $N>d$ use a directed cycle of d states. Advance deterministically, emitting zeros, until a distinguished state. There, tick with probability $1/(q+1)$ and otherwise advance with a zero. Choose the initial state so the first opportunity to tick is at use $N-qd\in[1,d]$. The target requires exactly q missed opportunities and then a tick. This is the single-block case of the [enhanced multicyclic family](RECORDS.md#a-lower-bound-for-the-comparison-tick). It works in both classes. For $N\le d$ use a deterministic path.

## From a cycle family to a geometric count

Condition on an [ordered path of last departures](README.md#conditioning-on-a-path-of-last-departures) of k states S, including its final tick. Put $m=N-k$ and let U be the other states. Use the [restriction to states with a positive path to a tick](CUTS.md#conditioning-on-the-first-stop). This preserves every finite successful trajectory. Paths that never tick contribute zero. On the retained graph the non-exit series converge at one, as every state has a positive probability of ticking within d steps. We can keep d as the original dimension bound.

The conditional law of the excess over k has probability generating function $G(z)/G(1)$ with
$$
 G(z)=\det(I-zQ_U)/\det(I-zQ).
$$
The [cycle expansion](CYCLES.md#a-positive-expansion) of either determinant uses disjoint collections of cycles, with a minus sign for each cycle. The weight of one cycle is the product of its edge weights times z to its length. Within each family i put $a_i(z)$ equal to the sum of its cycle weights and $b_i(z)$ equal to the sum over cycles avoiding S. There is at most one cycle from each family in a collection. Any choices from separate families are disjoint. Thus
$$
 G(z)=\prod_i G_i(z),\qquad
 G_i(z)=\frac{1-b_i(z)}{1-a_i(z)}
       =1+\frac{a_i(z)-b_i(z)}{1-a_i(z)}.
$$
Write $a=a_i(1)$ and $b=b_i(1)$, so $0\le b\le a<1$. Indeed $1-a$ is the positive determinant of the corresponding principal restriction.

The normalized factor $G_i(z)/G_i(1)$ is identically one if $a=b$. Otherwise draw an independent switch, active with probability
$$
 \omega=\frac{a-b}{a(1-b)}\le1 .
$$
An inactive factor contributes zero excess. If active, use a geometric count J with $\Pr(J=j)=(1-a)a^j$, $j\ge0$. Independently prepare a list of positive lengths. The first has generating function $(a_i(z)-b_i(z))/(a-b)$, and every subsequent one has generating function $a_i(z)/a$. Draw independently and add the first J lengths, the empty sum being zero. This gives precisely the factor above. In particular, an unvisited cycle can contribute to a later length without being eligible for the first. Each length is at most the state count of that family.

## One list

Condition on the switches and lists, leaving only the counts random. For one active list there is at most one count j hitting m. Since $m=N-k\ge N-d>(q-1)d$, any such count satisfies $j\ge q$. Its probability is bounded by
$$
 (1-a)a^j\le(1-a)a^q\le\frac{q^q}{(q+1)^{q+1}} .
$$
This proves the first assertion after averaging. For $N>2d$ the bound is at most $4/27$. If both switches are inactive, a positive excess is impossible.

## Two lists

Let $N>2d$, so $m>d$. It remains to consider two active lists. Let their length caps be $d_1,d_2$ with $d_1+d_2\le d$. Let the two independent geometric counts have parameters p and r, so $(i,j)$ has probability $(1-p)(1-r)p^i r^j$. Condition on the two length lists. Call a pair feasible if the two partial sums add to m. Holding either count fixed, at most one value of the other works. Neither one jump nor one jump from each list can suffice.

**If every feasible pair uses at least three jumps**, the probability is at most
$$
 B(2,3)=4(2/5)^2(3/5)^3=432/3125<4/27.
$$
Here is the [simplex argument](../README.md#a-conditional-single-tick-bound) for fixed lists. Mix $u\in[0,1]$ with density $(1-p)(1-r)/(1-v)^2$ where $v=up+(1-u)r$. Given u take a count l with mass $(l+1)(1-v)^2v^l$, and independently an infinite list of choices of the first or second list, with probabilities $up/v$ and $(1-u)r/v$. Use the first l choices, taking the next length from the indicated list at each choice. Indeed the joint mass at counts $(i,j)$ after mixing is
$$
 (1-p)(1-r)p^i r^j(i+j+1)\binom{i+j}{i}
 \int_0^1u^i(1-u)^jdu=(1-p)(1-r)p^i r^j .
$$
For a fixed list of choices the total length strictly increases. At most one l works. Its mass is at most $B(2,3)$ since the optimized count masses decrease with l.

**A feasible pair uses two jumps.** Exchange lists if necessary so $(0,2)$ works. Both of the first two lengths on the second list exceed $d_1$, since they add to $m>d_1+d_2$ and each is at most $d_2$. A pair with $j=1$ needs $i\ge2$. For $j=0$ it needs $i\ge3$, and if there is a feasible pair with $j=1$, reaching $j=0$ from there requires at least two more jumps of the first list. In that case $i\ge4$.

If there is no feasible pair with $j=1$, use the upper bound $(1-p)(1-r)(r^2+p^3)$. Otherwise use $(1-p)(1-r)(r^2+p^2r+p^4)$. The following estimates apply directly to each expression.

* If $r\ge p$, both parentheses are at most $r^2(1+p+p^2)$. Multiplying gives at most $(1-r)r^2\le4/27$.
* If $r<p\le1/2$, the terms after multiplication cost at most $1/16$, $1/32$, $1/32$ respectively for $r^2,p^2r,p^4$. For the alternative $p^3$ term use at most $1/16$. Indeed $r^2(1-r)$ increases up to $1/2$, $r(1-r)\le1/4$, and $p^j(1-p)$ increases through $1/2$ for $j\ge2$. Either total is at most $1/8$.
* If $r<p$ and $p\ge1/2$, compare both parentheses to $p^3+p^2r+pr^2+r^3$. Subtracting the second parenthesis gives $p^3(1-p)-r^2(1-p-r)\ge0$, because $r^2(1-p-r)\le4(1-p)^3/27$ and $p^3\ge4(1-p)^2/27$. Subtracting the first gives $p^2r-r^2(1-p-r)\ge0$ by $r<p$ and $1-p\le p$. After multiplication the comparison expression is the probability of exactly three jumps, at most $B(2,3)$.

Averaging proves the second assertion.

## More separate families

Partition the states into r sets. Require every simple cycle to lie within one set and every two in the same set to meet. Let the maximum simple cycle length be L, taking the acyclic case separately as it cannot tick later than d. After choosing the switches, give any inactive list geometric parameter zero. Fix all length lists as before. At least
$$
 j=\lceil (N-d)/L\rceil
$$
jumps are needed for $N>d$. The corresponding probability is at most
$$
 B(r,j)=\binom{r+j-1}{j}
 \left(\frac{r}{r+j}\right)^r\left(\frac{j}{r+j}\right)^j.
$$

Indeed in the [simplex mixture](../README.md#a-conditional-single-tick-bound) take a uniform point $u_i$ of the r-coordinate simplex. With geometric parameters $p_i$, set $v=\sum_i u_i p_i$. Weight the point by $\prod_i(1-p_i)/(1-v)^r$. Draw a count l with probability $\binom{r+l-1}l(1-v)^r v^l$ and choose successive lists independently with probabilities $u_i p_i/v$ when $v>0$. At $v=0$ the count is zero. The simplex moments give the joint law of independent geometric counts as in the two-list calculation. The total length strictly increases and the optimized count masses decrease with the count. Thus $B(r,j)$ suffices, or any smaller such bound obtained by keeping the particular skeleton's excess in place of $N-d$.

If $N>2d$ and $L\le d/7$, then $j\ge8$ and
$$
 B(r,j)\le B(r,8)\le 8^8 e^{-8}/8!<4/27 .
$$
For fixed j the formula increases with r to $j^j e^{-j}/j!$ by the ratio test, using that $(1+1/r)^{r+1}$ decreases. The strict comparison uses $e>27/10$.

For $N>2d$ and $L\le d/r$ we have $j\ge(q-1)r+1$. We compare $B(r,(q-1)r+1)$ to the one-family bound at all $q\ge2$. For $q=2$ we have $B(2,3)=432/3125$ and $B(3,4)<4/27$. For $r\ge4$ use
$$
 B(r,r+1)<B(r,r)=\binom{2r}r/2^{2r+1}\le35/256<4/27
$$
by the ratio of consecutive central binomial probabilities.

Now allow q to vary continuously using $\binom{r q}{r-1}$ for the binomial coefficient, a polynomial divided by $(r-1)!$. Set $x=rq+1$ and $y=x-r$. The logarithmic derivative in q of $B(r,(q-1)r+1)$ is
$$
 r\left(\sum_{i=1}^{r-1}\frac1{y+i}-\log(x/y)\right) .
$$
Each summand is at most the integral of $1/t$ over the unit interval centered at $y+i$ by convexity. The two remaining half intervals in $[y,x]$ have total length one and mean coordinate $(x+y)/2\le rq$. Their combined integral is at least $1/(rq)$, again by convexity. The derivative is therefore at most $-1/q<\log(q/(q+1))$, the latter being the logarithmic derivative of $q^q/(q+1)^{q+1}$. This proves the claimed comparison.

## Consequence for the equal-block construction

In the [enhanced multicyclic construction](RECORDS.md#a-lower-bound-for-the-comparison-tick) with block length L there are $r=\lfloor d/L\rfloor$ disjoint repeating blocks and a deterministic final chain. The only possible cycles are the blocks themselves. Assign any tail states to the last block's set. The hypothesis $L\le d/r$ holds, including when the starting state shortens the first traversal. Thus for $N>2d$ the best member of that construction has probability **exactly** $q^q/(q+1)^{q+1}$, attained with one block. The preceding argument does not impose equal transition probabilities or a particular initial state in the upper bound. It does not settle the unrestricted optimum.

## Finite controls

Run `python3 -IBS intersect.py`. The [replay](intersect.py) propagates 624 attaining cases exactly, checks the two-list bounds on rational arguments and tests the length implications on short lists. It classifies all 512 directed three-state supports, including loops. With each allowed zero edge given weight $1/4$, it checks the stated bounds from every starting state through use 15 on the 208 supports of the first kind and 138 additional supports of the second kind. The 166 other supports receive no claim from this test. The general proof does not assume these transition weights.
