# Two states at deterministic complexity five

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial solution.** An observer asks a classical device for one bit at each use. Its rule stays fixed. Given its current state, it draws an output bit and the next state jointly. Write $P_d(w)$ for the greatest probability of the specified word w using d states, including a choice of starting distribution, and $D(w)$ for the least number of states giving certainty.

**Theorem.** For every binary word with $D(w)\ge5$,

$$
P_2(w)\le4/27=P_2(00001).
$$

Thus the comparison with the single tick at the same deterministic complexity holds for two states when $D(w)=5$. The different record `010100` also attains the bound. Of the sixteen shortest obstructions up to complement, the other fourteen have probability at most $7/50<4/27$. The theorem leaves open the same-complexity comparison for $D(w)>5$.

We use the factor method of [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178). The proof of the two-state tick value below also gives its exact value at every length. The other words require only one short inequality and [finite integer counts](two.py). No search over transition probabilities enters the proof.

## The single tick at every length

Use nonnegative two-by-two matrices $T_0,T_1$ with row-stochastic sum, where $T_h(s,t)$ is the joint probability of bit h and destination t from s. We may take a fixed starting state since any starting distribution gives an average. For every $N\ge3$ put $h=\lfloor(N-1)/2\rfloor$. Then

$$
P_2(0^{N-1}1)
=\max\left\{(N-1)\frac4{N^2}\left(\frac{N-2}{N}\right)^{N-2},
\frac{h^h}{(h+1)^{h+1}}\right\}.
$$

**Attainment.** For the first value start in the first state. Wait with probability $(N-2)/N$ in either state, else advance. Emit 1 on the second advance only, returning to the first state. The first advance can occur at any of the first $N-1$ uses. For the second value alternate states deterministically. Emit 0 on every use of the parity opposite to N. At uses of the same parity as N emit 0 with probability $h/(h+1)$ and 1 otherwise. Before use N there are h such trials.

**Upper bound.** It suffices to work with strictly positive kernels by continuity. Let $Q=T_0$ have eigenvalues $\lambda>\mu$. These are real by the quadratic formula, with $0<\lambda<1$ and $|\mu|<\lambda$ by positivity and the row sums. Let $s_j$ be the probability of j initial zeros. Then $s_0=1$, and by the two-by-two characteristic identity,

$$
s_{j+2}=(\lambda+\mu)s_{j+1}-\lambda\mu s_j.
$$

The sought probability $s_{N-1}-s_N$ is affine in $s_1$ at fixed eigenvalues. We can bound it at the ends of any interval containing the actual $s_1$. At the upper endpoint $s_1=1$ its value is

$$
L_N=(1-\lambda)(1-\mu)\sum_{j=0}^{N-2}\lambda^{N-2-j}\mu^j .
$$

Indeed the first differences satisfy the same recurrence and start at zero and $(1-\lambda)(1-\mu)$. This formula also defines $L_2$.

If $\mu\ge0$, take the lower endpoint $s_1=\mu$, valid since both diagonal entries are at least $\mu$. This gives $\mu^{N-1}(1-\mu)$, bounded by the second value since $N-1\ge h$. For the upper endpoint write $z=t\lambda+(1-t)\mu$. The sum in $L_N$ equals $(N-1)\int_0^1 z^{N-2}\,dt$. Since

$$
\int_0^1\frac{(1-\lambda)(1-\mu)}{(1-z)^2}\,dt=1,
$$

$L_N$ is an average of $(N-1)z^{N-2}(1-z)^2$. Its maximum is the first value in the theorem.

If $\mu=-r\lambda<0$, then $0<r<1$. The inequality $s_2\le s_1$ gives the lower endpoint

$$
s_1=\frac{r\lambda^2}{1-\lambda+r\lambda}\le\lambda^2 .
$$

There $s_2=s_1$, so the desired difference is $s_1L_{N-1}$. Each alternating sum in $L_j$ is at most $\lambda^{j-2}$. Hence this endpoint gives at most $\lambda^{N-1}(1-\lambda^2)\le\lambda^{2h}(1-\lambda^2)$. For even N the upper endpoint $L_N$ is also at most $\lambda^{2h}(1-\lambda^2)$. For odd N use

$$
(1+r\lambda)\sum_{j=0}^{N-2}(-r)^j
=(1+r\lambda)\frac{1-r^{N-1}}{1+r}\le1 .
$$

Then $L_N\le(1-\lambda)\lambda^{N-2}$. All these bounds are at most the maximum of $(1-z)z^h$ on $[0,1]$, giving the second value.

At $N=5$ the two values are $432/3125$ and $4/27$, respectively.

## The word 010100

Write $a\ge b$ for the probabilities of emitting 0 at the two states. Let $R=T_0T_1$, $p=R\mathbf1$, $P=\max_i p_i$ and $v=T_0^2\mathbf1$. The required probability vector is $R^2v$. If $P\le1/4$ it is bounded by $P^2\mathbf1$.

Otherwise the maximum P must occur at the first state, since the second has $p_2\le b(1-b)\le1/4$. We have $P\le a(1-b)\le1-b$. Thus $v_1=a-P\le1-P$ and $v_2\le b\le1-P$. Every entry of $R^2v$ is at most $P^2(1-P)\le4/27$. For equality alternate the states, emitting 0 on odd uses and choosing 1 with probability $2/3$ on even uses.

## The finite list

Every word with $D\ge5$ contains a shortest such factor. Its probability bounds the whole word from above by starting the device at that factor with the induced distribution. Both one-symbol truncations have complexity at most four. Prepending one state to a generator for the right part gives complexity exactly five.

For completeness, $D(w)$ is the least positive j for which the suffix starting at j occurs in w with the last symbol omitted, indexing from zero and allowing the empty suffix. Indeed a machine giving certainty may fix one positive transition per state and one positive initial choice. The resulting deterministic path gives w. Reusing a state at positions $i<j$ forces the later suffix to occur at i. Conversely that equality allows a deterministic loop from the state at $j-1$ back to i.

The shortest factor has length at most 17. Otherwise the two four-state deterministic generators for its truncations agree for at least 16 steps on their overlap. Including the state after those steps gives 17 pairs from at most 16 possibilities. A repeated pair forces agreement forever, so the first generator would give the whole word. Complementation allows the first bit to be 0. The checker extends every prefix of complexity at most four and tests the first failure and the other truncation. This gives the two words above and the fourteen below.

## Counting lists for the two states

For each state prepare a private list of ten independent draws from its transition row. The two lists are independent. On each visit use the next unused draw of that state's list. This gives the same path probabilities as the device throughout these tests, all of length at most eight.

Each draw has four possible types, the pairs (bit, destination). Conditional on the counts of each type, the order in each list is uniform. There are $\binom{13}{3}=286$ possible count vectors per list. We can bound every choice of the transition probabilities at once by counting the fraction of successful orders at each pair of count vectors.

Write $C(a)=(\sum_i a_i)!/\prod_i a_i!$ on nonnegative vectors and zero otherwise. For total counts a and b the number of ordered pairs of lists is $C(a)C(b)$. Fix the starting state as 0 by relabeling. For each of the $2^{|w|}$ destination paths, the specified bits and destinations prescribe an ordered initial segment of each list. If their count vectors are u and v, there are exactly $C(a-u)C(b-v)$ completions. Distinct paths are disjoint because the lists determine the entire path. Thus the conditional fraction is

$$
\frac{\sum_{\text{paths}} C(a-u)C(b-v)}{C(a)C(b)}.
$$

The table gives the largest fraction for each word. These fractions are upper bounds on the original probabilities. A particular count pair need not be obtainable with certainty by independent draws.

| Largest fraction | Words |
|---:|---|
| $1/9$ | 000110 |
| $7/120$ | 001011, 001110 |
| $2/15$ | 010011, 011100, 0101110, 0110111, 0111010, 00010000 |
| $1/10$ | 0011000 |
| $491/14175$ | 0011010 |
| $7/50$ | 0100101 |
| $1/21$ | 0110010, 01110110 |

Run `python3 -IBS two.py` here. It checks the two equality examples and the integer comparison at all $14\cdot286^2$ count pairs. As a control, the total number of successful pairs of lists for each word must be $4^{20}/2^{|w|}$, the count when all transitions are equally likely.
