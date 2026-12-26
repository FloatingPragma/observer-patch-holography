# Can a single persistent bias account for a returned answer?

**It can account for the whole proposed sequence of signs. It fails on one more reading.** In 30,720 two-page comparisons there were 9,137 opposite pairs and 3,437 negative returns. They never coincided. Exchanging the returns of neighbouring trials kept both totals and gave 979 coincidences.

[Plan](RETURN_PLAN.md) · [Service and readers](return_trial.py) · [Counts](return.json) · [Repeated rule](return_rule.py) · [Tests](test_return.py)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a proposed identification for OPH-04 and OPH-05. The two-page comparison runs on the existing law. The unlimited sequence below is a design constraint for an extension.

## 1 · What is actually joined

Each matched pair starts with the adjacent questions in the [plan](RETURN_PLAN.md). Each question uses the signed reset of the last answer. All 80 homes start at port 1. An adjacent sharp question has mean $g=1/\sqrt5$ for every retained port. Let $s,z$ be the two independent answers. After hearing $s$, the second home turns its current port by $z-s$ steps about an adjacent axis. Equal answers give the current port again, hence a certain positive reply $t$. Unequal answers move two places around that ring and give mean $-g$.

Both homes read $i=s$, $j=st$ and $f=jz$. If $i\ne j$ then $t=-1$, which requires $s\ne z$, hence $f=+1$. The last comparison aligns **an earlier axial reply** with the reported sign. Its use of that sign is visible. There is no fresh third probe in these books.

## 2a · Work backwards from the repeated question

Start with the [conditional reconstruction](STEERING.md). Let $M$ be the six axial means, $T$ the six by six array of predicted products and use the inner product of contrasts $\langle x,y\rangle=\sum_a x_a y_a/2$. Apply a row of $T$ by this same inner product. On the three-dimensional span of native responses the [exact identities](test_return.py) are

$$
d=\langle M,M\rangle=(3-2g)/5,\qquad
T=T^*,\qquad TM=M,\qquad T^2=(1-d)I+MM^* .
$$

Consider using each conditional response as the next question. Reverse its direction on a negative result. This reuse is a proposed operation. For a unit question $v$, let $x=\langle M,v\rangle$. Write $i=\pm1$ for the next sign. The [calculation](return_rule.py) gives

$$
P(i\mid v)=\frac{1+i x}{2},\qquad
F_i(v)=\frac{Tv+i M}{1+i x},\qquad
x'=\frac{x+i d}{1+i x}.
$$

Here $i$ denotes a real sign throughout. By the identities above, $F_i$ preserves length one and $F_-F_+=F_+F_-=I$. Hence every sequence reduces to its signed count $k$. With $r=\sqrt d$ the coordinate $\operatorname{atanh}(x/r)$ increases by $i\operatorname{atanh} r$. Each starting port satisfies $|x|<r$. This is an additive coordinate on responses. A change of question can run it backwards. No duration is inferred.

Start on the native question $u_0$ with $x=g$. Two successive signs $i,j$ have probability $(1+(i+j)g+ij d)/4$. Ask how often a sharp check on the initial direction would answer negatively after those signs. The joint probability is the preceding weight times $(1-\langle u_0,F_jF_i(u_0)\rangle)/2$. It vanishes for opposite signs and equals $(1-g)/10$ for each of the two equal pairs. Direct enumeration of $s,z,t$ gives exactly those eight probabilities for $(i,j,f)$ on all twelve possible resets. This is a match of distributions between two specified procedures. It leaves the causal interpretation open.

### A rival that gets every sign right

Choose once between two biases $+r,-r$ with probabilities $(1\pm x/r)/2$. Given the bias, emit independent signs of that mean. After any sign $i$ the posterior mean becomes $(x+i d)/(1+i x)$ by Bayes' rule. Thus even infinitely many sign probabilities would leave this rival tied.

Suppose the rival also returns a sign using only that same bias and fresh independent noise. For either bias the probability of opposite signs $B$ is $(1-d)/2$. It follows that $B$ and a negative return $N$ are independent even if the return probabilities differ arbitrarily between the two biases. The books reject this added restriction. A detector using the individual earlier signs remains possible. Indeed this experiment supplies one.

## 2b · What both partners read

At each of the 128 bookings both partners recover the same six triples from their own pages and direct copies. The [receipt](return.json) gives the atlas hash, seed range, digest over the complete books and counts in lexicographic order, negative first. A separate replay rebuilds every request, sharp draw, signed reset, relayed copy and terminal delivery. The first release agrees under all three orders.

| First two signs | Negative return | Positive return |
| --- | ---: | ---: |
| $--$ | 1,679 | 2,300 |
| $-+$ | 0 | 4,611 |
| $+-$ | 0 | 4,526 |
| $++$ | 1,758 | 15,846 |

All twelve [planned comparisons](RETURN_PLAN.md) pass. Since every triple has the same probabilities for every earlier history, the fresh independent ticket assumption gives the product distribution across trials even when the retained ports differ. The simultaneous 95 percent upper bound for $P(B,N)$ is .000201 rounded up. Multiplying the lower marginal bounds gives more than .02927. The swapped estimate .03187 with radius .01418 includes the independent forecast. This control uses the same books with paired returns exchanged. No release is discarded.

## 1 · The memory constraint for a general repair

Suppose a time-homogeneous machine must supply this joint distribution **for every length**, starting on $u_0$, with a terminal probe allowed after any word. Only its retained label can link earlier signs to the future. Allow arbitrary real transition probabilities, including stochastic updates, with fresh independent draws. Every sign word has positive probability. The chance of a negative terminal answer is zero exactly at count zero. Indeed the two updates are inverses, and at every nonzero count the scalar has changed strictly, so the unit vector differs from $u_0$.

For each $k$ from $0$ to $n$ take the set of possible labels after $k$ positives. A suffix of $k$ negatives followed by the terminal probe cannot return a negative from **any** of these labels. After any other number of positives that suffix must sometimes give a negative. Thus no one of the $n+1$ sets contains another. With $L$ labels there are at most $\binom{L}{\lfloor L/2\rfloor}$ such sets. To see this, take a uniformly random ordering of the labels. At most one of the sets is a prefix, and each set of size $j$ is a prefix with probability $1/\binom{L}{j}$. This proves the bound already for words through length $2n$. No fixed finite label count suffices for arbitrary lengths. Supplying a readable journal or a growing counter changes the assumption.

Even the **signs alone** have a restriction. The two-bias model uses $r$ outside $K=\mathbb Q(\sqrt5)$ because the field norm of $d$ is $41/125$, which is no rational square. No finite homogeneous machine with transition and emission probabilities in $K$ gives all these sign words. In each recurrent class its long-run mean sign belongs to $K$ by the stationary linear equations and uniqueness. The time average converges to that mean in the entered class, also for a periodic class. The proposed sign series instead has time averages $+r$ or $-r$ almost surely. This argument allows arbitrary initial weights. It concerns a fixed machine, with no external history consulted at each step.

### An implementation with access to the count

A starting axis and one signed count suffice. Reconstruct the question by applying the uncancelled updates. At any count two private native sign products suffice to emit the next sign. Thirteen suffice for a terminal check on any native axis. Both worst cases occur after a single negative sign. These costs use the [same access rules](SIGN_CHANNEL.md), with rational randomization free. Arithmetic precision and the space to hold the count can grow.

The [certificate](test_return.py) checks every starting axis and both signs of the count through magnitude 12. For the infinite tails, work in both real embeddings of $K$. All response vectors still have unit length, $0<d<1$ and the scalar moves monotonically towards the signed limit $\pm r$. At magnitude 12 the squared distance to $\pm M/r$ is $2(1-|x|/r)<1/250^2$ in both embeddings. Every later contrast and scalar in that tail therefore differs from its value there by less than $2/250$. For a contrast $a+b\sqrt5$ this bounds the changes in $a,b$ by $1/100,1/250$ respectively, by adding and subtracting the two embedded values. The checks compile all four corners of each enclosing box. Rational mixtures cover the interior because the coordinates are rational, and unused draws may be ignored.

The proposed extension has no new claim of independent local decisions across a pair. It requires the signed history and a specified use of the conditional response. The two-page experiment alone cannot establish unbounded memory, an autonomous clock, a particle or its mass.

~~~sh
python -B -m model.candidate_laws.janus_balance.return_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_return.py
~~~
