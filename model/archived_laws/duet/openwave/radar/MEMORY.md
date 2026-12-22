# How much of a route does the next payment remember?

**Two histories end at 1 with identical directed crossing counts
and the same last arrival. The probability of paying 2 next differs
by 0.00002125256.** The difference can persist past arbitrarily
long identical sequences of payments. Nine real coordinates suffice
to predict the repeated returns by linear updates, and fewer cannot.

[Calculation](memory.py) · [Bounded inputs and predictions](memory.json)
· [Rank proof](Memory.lean) · [What one tick does](ONE_TICK.md)

## 2a · Which records distinguish the histories?

Use [the one-spare preparation](LOCATE.md) with the thermal triplet
at 2. Condition on the first departure from 0 going to 1. Write **2**
for the next two payments going from 1 to 2 and directly back to
1, and **5** for the corresponding trip via 5. These are events of
the free process. A missed match counts zero. No questions are
scheduled and every wait is allowed. In contrast to the sender-only
location test, observers 1, 2 and 5 compare shared payments. In
particular the visitor confirms that its next outgoing payment
went back. Two entries in 1's own list alone could miss a detour.

| Three trips | Chance of the prefix | Chance of paying 2 next | Predicted from other words |
|---|---:|---:|---:|
| 252 | 0.00120747501 | 0.30678537209 | 0.30678537209 |
| 522 | 0.00120783841 | 0.30680662465 | 0.30680662465 |

The price, arrival name, total number of payments and counts in both
directions on every edge agree at the comparison. Neither elapsed
time nor the number of questions has been fixed. A model reading
those clocks may retain additional information. All probabilities
here are calculated for the specified instrument. These rare prefixes
have no asserted sample resolution.

## 1 · What an exact reader needs

For holder $h$ let $L_h$ be the diagonal block of the
[first-return system](REVERSAL.md#1--summing-all-paths), now in the
forward convention acting on unnormalised mixtures. It is 1200 times
identity minus the weighted sum of all operations that leave the half
there. Let $C_{hj}$ be the weight of a successful move to $j$ including
its filter. The next payment map is $C_{hj}L_h^{-1}$, by the geometric
sum over the stay. A uniform positive probability of leaving on each
proposal makes the sum finite in expectation. Each departure from
2 has three equiprobable destinations at **every** history because
all three neighbours are upper and the transfer filters coincide.

Write $X$ for the update on trip 5 and $Y$ for trip 2, with the
probability of success included. Starting with the thermal mixture
$s$ and using the trace row $u$, let $q_n=u X^n s$ be the chance of
$n$ consecutive trips via 5. A Hermitian three by three matrix has
nine real coordinates. This gives a nine-dimensional representation
without keeping the earlier answers.

Form $H_{ij}=q_{i+j+1}$ for $0\le i,j\le8$. The 448-bit interval
calculation from the rounded inputs gives

$$
 -7.002\times10^{-170}<\det H<-7.001\times10^{-170}.
$$

For any fixed linear update with $m$ coordinates,
$H=OC$ with rows $O_i=uX^i$ and columns $C_j=X^{j+1}s$. The rank
is at most $m$. [Memory.lean](Memory.lean) checks the bound over
the complex numbers and the implication from a nonzero determinant.
The endpoint calculation and the instrument supply its hypotheses.

Thus a time-independent hidden Markov model read at the loop
boundaries needs at least nine hidden alternatives if they carry
all predictive information. A single quantum memory with fixed
linear operations on density matrices needs dimension at least three
if it has no extra memory. Duet attains the latter bound on these
words. This lower bound does not certify a unique physical carrier
or the impossibility of larger classical models.

## Predicting a different route

For $r=2,5$ tabulate $D_r(i,j)$, the probability of $j+1$ trips
via 5, then one via $r$, then $i$ via 5. In temporal order the
records are read from left to right. In column convention
$D_r=O T_r C$, where $T_2=Y$ and $T_5=X$. Therefore

$$
 D_r H^{-1} = O T_r O^{-1}.
$$

Start with $(q_0,\ldots,q_8)^\top$ and multiply by these two
recovered maps in the observed order. The first component gives
the prefix probability. To get the next share to 2, append trip 2,
divide the resulting probability by that of the prefix and multiply
by three for the return choice at 2. The [100 inputs](memory.json)
all contain at most one trip via 2. Both tests in the table require
two, and the prediction with the extra trip requires three. Input
errors up to $10^{-84}$ give agreement with the direct probabilities
to within $10^{-14}$. This is a consistency check against other
consequences of the law. The inversion is ill conditioned and
$q_{17}$ is only about $1.17\times10^{-16}$.

The same argument excludes a fixed limit on how many **recent
payment names** matter. The normalized mixtures after 252 and 522
are different by the next-share test. Since $C$ has full rank
and every column is in the image of $X$, $X$ is invertible.
Appending any common number of 5 trips keeps the two normalized
mixtures distinct. The rows of $O$ separate them. Some probability
of one through eight further 5 trips must then differ, even though
the length and all directed totals still agree. The proof gives
no uniform lower bound on the size of this difference.

## A shorter check of equilibrium reversibility

Let $p(w)$ include one more requirement after the indicated trips.
The next payment must go from 1 to 0. For
$W=(\varnothing,2,22,55)$ set $G_{ij}=p(\mathrm{reverse}(W_i)W_j)$.
Use the integer vector $v=(-37,-336,2997,2997)$. It was chosen
after inspecting the native predictions. The sign test is a finite
counterexample, with no statistical significance assigned to this choice.

| Preparation or control | $v^\top G v$ |
|---|---:|
| Original phase | −0.00000735763518 |
| Same filters with ready phase removed | +0.000146223412 |

The sign survives absolute error $1.8\times10^{-13}$ per probability,
since the error is bounded by that tolerance times $6367^2$.
At most four trips enter any reading.

Why must an equilibrium reversible model give a nonnegative answer?
Assume a stationary Markov chain on finer alternatives at payment
epochs, with the holder a function of the alternative. Require
detailed balance and sample the launch as an equilibrium 0→1 crossing.
At 1 let $t$ be the probability of paying 0 next, as a function of
the hidden alternative. By detailed balance the launch distribution
is proportional to the stationary weight at 1 multiplied by $t$.
The transition block 1→$j$ has adjoint $j$→1 in the stationary
inner product. Each out-and-back operator is self-adjoint.
Consequently $G$ is a positive multiple of the Gram matrix of the
four word operators applied to $t$. Any mixture of such matched
preparations obeys the same inequality.

Duet's ignored pre-launch answers preserve the thermal ensemble.
Even in equilibrium the 0→1 payment at these two upper homes has
constant weight and leaves that ensemble unchanged. The test excludes
the matched detailed-balance account. A biased launch, a clock with
additional memory, or nonreversible hidden transitions can evade the
hypotheses. Zero mean current through every edge still holds.

## 2b · Scope

This is a comparison of matched contacts, without assigning a time
interval to payment order. The [one-tick test](ONE_TICK.md) adds a
local clock on the same preparation. The rank alone supplies neither
a rotation of space nor a rest energy. It also leaves the
[twelve reversible port responses](../CENTRAL.md) and the electric
unit in OW-12 open.
