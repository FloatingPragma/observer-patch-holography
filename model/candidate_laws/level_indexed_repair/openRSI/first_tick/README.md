# What if the first tick is on time but the next answer breaks the cycle?

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial result in every dimension.** An observer asks an autonomous classical device for one bit per use. A device with d states can certainly wait until use d to give its first 1. Every continuation it can also guarantee must follow one of d cycles. How likely can a specified violation of that cycle be?

Write $P_d(w)$ for the largest probability of the word w over such devices, including their initial distributions. Write $D(w)$ for the least number of states sufficient for certainty. Put

$$
c_j=\left(\frac{j}{j+1}\right)^{j+1}.
$$

**Theorem.** For $d\ge2$ let $w=0^{d-1}1Y$. If $D(w)>d$, then

$$
P_d(w)\le\max\{c_{d-1},8/27\}<1/e.
$$

For $d\ge3$ this is $c_{d-1}$, strictly below the probability $c_d$ attainable on the single tick at step $d+1$. In particular, when $D(w)=d+1$ this proves the comparison with the single tick at the same complexity. Interchanging the bits, taking a word containing the tested factor, or [replacing the bits by two incompatible blocks](#changing-the-alphabet-of-blocks) preserves the probability bound.

At six states, both `00000110` and `000001000000` have complexity seven. Each has probability at most $(5/6)^6$. The common prefix `000001` alone admits certainty. A first 1 later than step d already obeys the bound $c_d$ by [Qian's theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752). [A long gap anywhere](SHARP.md) also gives the sharp dimension bound, including the case of an earlier first 1. [Every word with at most two changes](SWITCH.md#every-binary-record-with-at-most-three-runs) also obeys the bound. [Observer 19](BOOK.md) gives five tests at complexity 19. Arbitrary binary words remain open.

[Exact checks and controls](check.py) · [All records at four states](../four_states/README.md) · [All records at five states](../five_states/README.md)

[Update on the first tick](peak/README.md). The exact optimum through twice the number of states sharpens the dimension bound. The [full records](peak/RECORDS.md) give a separate comparison on 14 words.

## Which continuations break every cycle?

Use nonnegative matrices $T_0,T_1$ with row-stochastic sum. The entry $T_h(s,z)$ gives the probability of emitting h and moving from s to z. Write $T_U$ for the ordered product for a word U, taking the identity for the empty word, and $P_s(U)=(T_U\mathbf 1)_s$ for the probability from s. Two words are incompatible if they differ somewhere before the shorter one ends. Their probabilities add to at most one.

A machine achieving certainty may fix any positive initial choice and one positive transition per state. The resulting finite path has positive probability, hence the prescribed outputs. In a deterministic path the d states before outputs $0^{d-1}1$ must be distinct. Repeating one would repeat a cycle of zeros before the first 1. The next state therefore starts a cycle $0^r1$ for some $0\le r<d$. Conversely all these cycles are available. Thus exactly two kinds of Y prevent certainty.

1. Y begins with $0^d$.
2. $Y=0^r1Z$ for $0\le r<d$, with Z incompatible with Y. Indeed the next 1 fixes r, and the cycle continues precisely when Z is a prefix of Y.

For one state any word that prevents certainty contains both bits. Its probability is at most $p(1-p)\le1/4$ for single-use probability p of 1.

## A conditional single-tick bound

First suppose the two matrices are strictly positive. The first 1 occurs almost surely. At the end take a limit by mixing any pair of matrices with a strictly positive pair. Probabilities of fixed finite words are continuous in the entries. This also covers machines that can keep emitting zeros forever.

We use [Qian's last-exit argument](https://github.com/QingyunQian/OpenProblemHunter/blob/a15a6b656948a5860b55db2e2d2fc861cb4d03fc/problems/PC-005056-result/proof.md) with two details explicit. We may forbid a set of states before the tick, and we may score the continuation after the tick. In the first case keep just paths ticking before entering the forbidden set. A tick transition may land anywhere.

For each finite retained path take the final departure from the initial state, then the final departure from its successor, and continue to the tick. These departures give a skeleton of k distinct states before emissions. Before each final departure from state i there is a list of excursions back to i by zero edges. Each ends at its first return and avoids earlier skeleton states and the forbidden set. Inserting arbitrary such lists reconstructs precisely the paths with that skeleton. Conditional on a skeleton of positive probability the generating function of the excess time before the tick is proportional to

$$
\prod_{i=1}^k (1-F_i(z))^{-1},
$$

where $F_i$ sums the excursion probabilities with $z$ marking length. Each $F_i(1)<1$. The direct departures give a constant independent of the excursions. If the final state before the tick is t, the destination of the tick has law $T_1(t,\cdot)/a_t$, where $a_t=P_t(1)$. Thus the conditional probability of a continuation Y is $g_t=P_t(1Y)/a_t$, independent of the excess time.

For completeness, let U be uniform on the k-coordinate simplex and put $G=\sum_i U_i F_i$. The simplex moments

$$
\mathbb E\prod_i U_i^{m_i}
=\frac{(k-1)!\prod_i m_i!}{(k-1+\sum_i m_i)!}
$$

give the product above as $\mathbb E(1-G(z))^{-k}$ by expansion. For each U normalize by the value at one. The resulting law for $p=G(1)>0$ is the sum of independent positive jumps with generating function $G(z)/p$, stopped after an independent count of mass

$$
\binom{k+m-1}{m}(1-p)^k p^m
$$

at m. For $p=0$ there is no excess. A fixed infinite list of jumps reaches a specified positive excess for at most one count $m\ge1$. Maximizing that count mass at $p=m/(k+m)$ gives

$$
B(k,m)=\binom{k+m-1}{m}\frac{k^k m^m}{(k+m)^{k+m}}.
$$

The ratio $B(k,m+1)/B(k,m)$ is $(1+1/m)^m/(1+1/(k+m))^{k+m+1}<1$. Here $(1+1/u)^u$ increases and $(1+1/u)^{u+1}$ decreases to e, as follows by differentiating their logarithms. Hence $B(k,m)\le B(k,1)=c_k$. Restoring the positive weights $(1-G(1))^{-k}$ in the mixture preserves this bound. **Conditional on any skeleton with $k<d$, the probability of ticking on step d is at most $c_{d-1}$.**

## A long silence after the tick

Suppose Y begins with $0^d$. Put $h=\max_s P_s(0^d)$ and take a maximizing state z. For paths ticking before reaching z, the conditional bound applies with z forbidden. For paths entering z before any tick, condition on the first entrance time. The requested tick must then occur in at most d more steps, or its deadline has passed. Its conditional probability is at most $1-h$. The probability of the silence after the tick is at most h from every destination. Consequently

$$
P_d(0^{d-1}10^d)\le h\max\{c_{d-1},1-h\}
\le\max\{c_{d-1},1/4\}.
$$

## When the second tick fixes a cycle

Take $Y=0^r1Z$ with Z incompatible with Y. Write $W=10^r$, $V=1Z$ and $Q=T_W$. Define

$$
q_s=P_s(V),\qquad b_s=P_s(1Y)=(Qq)_s,\qquad g_s=b_s/a_s .
$$

Since V and $1Y$ both begin with 1 and are incompatible,

$$
q_s+b_s\le a_s. \tag{1}
$$

### What the short skeletons leave to prove

Put $c=c_{d-1}$. Pay the continuation probability $g_t$ at the first tick, discounted by a factor c except when the tick occurs on step d and all d states before it are distinct. This expected payment bounds success from above. Indeed any shorter skeleton contributes at most c times its conditional continuation probability. A skeleton with d states can tick on step d only with no excursions, precisely the undiscounted case. Extra discounted payments are harmless.

Draw in advance the successive states of a potential all-zero path using transition rows $T_0(s,\cdot)/(1-a_s)$. Independently at each position, stop with probability $a_s$ at its current state s. This reproduces the first tick and its starting state. Condition on the potential path. If its first d states repeat, the payment is at most c. Otherwise they include every state exactly once. Let t be the last of these d states. Given survival to t, the expected payment is at most

$$
b_t+(1-a_t)c\le\max\{c,g_t\}.
$$

At each earlier state s the update of a bound F on the remaining expectation is

$$
c b_s+(1-a_s)F\le\max\{c,(1-q_s)F\}.
$$

For $F\le c$ use $b_s\le a_s$. For $F\ge c$ use (1). All states other than t occur earlier. With $m=\max_{s\ne t}q_s$ the resulting bound is

$$
\max\{c,(1-m)g_t\}. \tag{2}
$$

### A return to the last state

Put $\alpha=Q(t,t)$. We claim $q_t\le a_t(1-\alpha)$. Since Z and Y disagree, V disagrees with the infinite repetition of W. Write $V=W^\ell L$ with L incompatible with W. If $\ell=0$, then $q_t\le a_t-P_t(W)\le a_t-\alpha$.

For $\ell\ge1$ split at the first W block that ends away from t. This gives

$$
q_t=\alpha^\ell P_t(L)+
\sum_{s\ne t} Q(t,s)\sum_{i=0}^{\ell-1}\alpha^i P_s(W^{\ell-1-i}L)
\le\alpha^\ell P_t(L)+P_t(W)-\alpha .
$$

The words $W^j L$ in each inner sum are pairwise incompatible. If L begins with 0 use $P_t(L)\le1-a_t$ and $P_t(W)\le a_t$. If L begins with 1 use $P_t(L)+P_t(W)\le a_t$. Both yield the claim.

The row sum of Q at t is at most $a_t$. Hence

$$
g_t\le\frac{\alpha q_t+(a_t-\alpha)m}{a_t}
\le m+\alpha(1-\alpha-m)
\le m+\frac{(1-m)^2}{4}=\frac{(1+m)^2}{4}.
$$

The penultimate step completes a square. Therefore $(1-m)g_t\le8/27$ by the maximum at $m=1/3$. Substitution in (2) proves the theorem.

## Changing the alphabet of blocks

Choose any two nonempty prefix-incompatible binary words A and B. Replace each 0 by A and each 1 by B. The matrices $T_A,T_B$ have row sums adding to at most one by incompatibility. Add any missing row mass to obtain a binary rule on the same d states. Nonnegativity makes every product probability weakly larger. The original coded word is therefore subject to the bound for the uncoded one. The two blocks can differ in length. For example replacing 0 by `01` and 1 by `1` turns the six-state test `00000110` into `01010101011101`. A prescribed factor of a longer word inherits the bound by starting from the state distribution at its first symbol.

## Checks and controls

The prefix $0^{d-1}1$ repeated three times has a deterministic d-state machine. On the single tick at step $d+1$, let a machine advance along d successive states with probability $d/(d+1)$ per step and otherwise wait. Emit 1 only on advancing from the last state. Exactly one wait before the tick gives probability $c_d$. The block condition matters as well. Substitution of `0` and `00` for the two bits makes every test an all-zero word that a single state can generate with certainty.

Run `python3 -IBS check.py` here. The [checker](check.py) compares every possible cycle with the suffix criterion for deterministic complexity at sizes two through eight and continuations through length ten. It finds 301 compatible continuations, 1,009 starting with the long silence and 13,019 breaking a cycle after a second tick. On three positive machines it also checks the return estimate and the discounted upper bound for every ordering of the distinct states. The proof for arbitrary dimension uses no enumeration.
