# Can the same questions read an arbitrarily long sequence?

**Janus Normals · construction and lower bound · 1 and 2a.** Yes, for any finite sequence of saved reference directions and with growing precision. A single repeated axis has a ten-step ambiguity. Two alternating oblique axes can avoid exact repetition. This is a calculation on a proposed interface. The [fixed-reference experiment](README.md) and [change of reference](ORDER_PLAN.md) each use at most two successive turns. No long sequence is attributed to their observers. The final law remains open.

[Exact construction](word.py) · [Checks](test_word.py) · [Sign census](search.py)

## What is supplied?

Start with a signed direction $v$. Let a reference $p$ act on it by the positive response $F_p$ derived in the [tie search](README.md#integer-check). To extend that response to subsequent inputs, assume the same linear transformation acts on mixtures at each step. The twelve original directions span the three coordinates, so the linear extension is unique. We supply the reference sequence, the option to leave the signal unread and the ability to reuse the entire local record. Deriving these choices from actual repair remains open.

For a pending input $x$, store the twelve numerators $y_q=Z q\cdot x$, where $Z=5\phi^2$. The computation only needs the signs and request chart, with arithmetic in $\mathbb Q(\phi)$. Let $P_p$ send each native question to the leading neighbour of its midpoint around $p$, twice. This permutes the chart by $4\pi/5$. The next numerators are

$$
 y'_q=2(p\cdot q)y_p-y_{P_p(q)}.
$$

Indeed $F_p^{-1}q=2(p\cdot q)p-P_p(q)$. The axial component stays fixed and negating the transverse component of a $4\pi/5$ turn gives a turn by $-\pi/5$. This proves the update on all twelve questions. Replacing $p$ by its opposite inverts it. The learner needs no continuous angle or external timestamp for the update.

## Why a sign reader still exists

An answer must use the private line $j$ and an orientation coin, without separately reading the fresh request. The pole distribution is the same as in the two-step experiment. We need conditional sign means $d_j\in[-1,1]$ satisfying $Dd=y$, with $D$ the [projection table](README.md#integer-check).

1. Restrict to the independent requests 0, 1 and 4. Write $g_j$ for the resulting three-component columns. Possible readings form the sum of the 15 segments $[-g_j,g_j]$. Its support in direction $n$ is $\sum_j|n\cdot g_j|$.
2. An exposed face fixes a sign on every line with $n\cdot g_j\ne0$. All remaining lines can vary. Every two-dimensional face therefore has a normal parallel to a cross product of two independent columns. Checking both signs of all 105 pairs covers every supporting face of dimension two.
3. For unit $x$ the maximum of $n\cdot y$ on the selected requests is $Z\sqrt{n^\top G n}$, with $G$ their Gram matrix. The [support check](word.py) squares both nonnegative sides and uses exact arithmetic. All 105 pairs pass, with equality at 60 pairs. Some pairs specify the same plane. Thus the whole ball fits inside the sign range.
4. To find the signs, reserve three independent columns for the end. For each other column in turn, choose its coefficient so that the residual belongs to the sum of the remaining segments. Each remaining face bounds the coefficient by an interval. Their intersection is nonempty by the previous step and induction. Choose its midpoint. Solve the last three coefficients by determinants. The other nine readings follow because both sides lie in the same three-dimensional image. The implementation checks all twelve before use.

At a fresh question draw a normal as before. Use fresh fair bits to resolve its first sign against the threshold $(1+d_j)/2$, then apply the pole orientation to both signs. With ideal independent bits the threshold comparison terminates almost surely. A deterministic seed provides an implementation of those draws. No uniform bit bound is claimed. This procedure admits algebraic thresholds depending on the record. It lies outside a fixed budget of extra bin draws followed by rational sign means.

## Why an arrival race cannot set this hand

For input 9 compare references 0 then 1 with 1 then 0. Take the final question along 0. The update above gives an exact difference of $(4+2\phi)/25$ in the two mean verdicts, hence $(2+\phi)/25$ in the probability of agreement. A concrete conditional difference of about 0.145 matters if both orders are legal for the same two incoming records.

Suppose two deliveries are simultaneously enabled, a hand composes one turn per delivery in service order, and a later recorded reply can see that composition. If every fixed input settled to the same book under both orders, averaging over common fresh probes would give identical probabilities. This example contradicts that conclusion. Any common probability must incur an error of at least $(2+\phi)/50$ on one order.

In the [measured comparison](ORDER.md) the second axis depends on a middle answer written after the first. Its order is fixed by that dependency. A future reader of incomparable incoming pages needs an order defined by the records, a joint update or a sector on which the two actions commute. An order chosen by the worker cannot support a shared clock under this settlement requirement.

## Two alternating axes have no exact period

Write $B=F_b F_p$ with $p\cdot b=\pm 1/\sqrt5$. For its rotation angle $\theta$, multiplication of the two unit rotation quaternions gives

$$
 2\cos(\theta/2)=2\left(\cos^2(\pi/10)-(p\cdot b)\sin^2(\pi/10)\right)
 =
 \begin{cases}
 (7+\phi)/5 & p\cdot b>0,\\
 (3+4\phi)/5 & p\cdot b<0.
 \end{cases}
$$

The products with their algebraic conjugates are $11/5$ and $1/5$. Neither number on the right is an algebraic integer. For rational $\theta/\pi$, the same quantity would be a root of unity plus its inverse, an algebraic integer. Hence $\theta/\pi$ is irrational in both cases. This concerns the products as effective rotations. The measured two-turn response alone does not establish that a home can continue applying them indefinitely.

For example, take $p=0$, $b=1$ and $v=9$ in the native chart. The first cycle has $v\cdot Bv=(9+2\phi)/25<1$. The input is off the rotation axis. Consequently $v\cdot B^k v<1$ for every nonzero integer $k$. A terminal question on $v$ after $n$ cycles followed by $m$ inverse cycles gives

$$
 \Pr(\text{reversal})=\tfrac12(1-v\cdot B^{n-m}v).
$$

It is exactly zero only when $m=n$. At any fixed nonzero error tolerance there are arbitrarily close returns by the pigeonhole principle applied to the phases. One agreement cannot certify equality. The contrast is an ensemble prediction.

## A cost any such reader must pay

Consider all prefixes of $n=0,\ldots,N$ cycles followed by a freely selected inverse suffix. Suppose the future law depends on the prefix only through one of $K$ classical memory states. Include accessible records and any shared randomness that can affect the suffix in this state. Let $S_n$ be its support after prefix $n$.

For suffix $m$ the reversal probability must vanish on all of $S_m$, since the terms being averaged are nonnegative. It must be positive somewhere on every $S_n$ with $n\ne m$. Hence $S_n$ cannot be contained in $S_m$. The supports form an antichain. In a uniformly random ordering of the $K$ states, a set of size $j$ is an initial segment with probability $1/\binom Kj$. At most one support can be an initial segment. Summing gives

$$
 N+1\le \binom K{\lfloor K/2\rfloor}.
$$

With deterministic prefix memory the supports are singletons and $K\ge N+1$. Thus a fixed finite classical memory cannot give the whole family exactly for unbounded lengths. A growing journal can meet this particular requirement. A bounded experiment makes only a finite demand.

These results address a conditional phase response. Neither an independent duration measured at another home nor a relation to a physical ruler follows. A clock test must still establish how two such responses sample one elapsed interval. The tests below use exact arithmetic on words and do not simulate further settlements.

~~~sh
m=model.candidate_laws.janus_normals.rotor
python -B -m "$m.word"
python -B -m pytest -q model/candidate_laws/janus_normals/rotor/test_word.py
~~~
