# How far can fresh comparisons carry a signal?

**Janus v1 comparison rule, proposed circuit.** The [listener panels](PATCHES.md) recover signals from copies. Suppose instead each author passes on only the result of a fresh comparison. With equally likely axes and at most three successors, even a reader collecting every distant reply loses the source information as depth grows. This is a theorem about a restricted circuit. The native settlements forward copies and fall outside it. The final law remains open.

## 2a · One fresh page

Choose the input direction $i$ before drawing an independent request $q$ with law $w$. Use the [Janus conditional pole probabilities](CANCELLATION.md) with a fresh private draw. Release the request, both signs $x,y$ and their product $b=xy$. Reversing the pole reverses both signs with the same probability and leaves $b$ unchanged. Thus $y$ is a fair bit even given $i,q,b$, and $x=by$. The informative part of the channel $K$ is

$$
\Pr(b=\pm1\mid i,q)=\frac{1\pm z_i(q)}2,\qquad z_i(q)=i\cdot q .
$$

The dot product denotes the [unit Gram table](README.md). Its square is one on the same axis and $1/5$ elsewhere.

The smallest constant satisfying $D(PK\|QK)\le\eta D(P\|Q)$ for every pair of input laws with finite relative entropy is

$$
\eta=\max_i\sum_q w(q)z_i(q)^2
=\frac{1+4\max_i [w(i)+w(-i)]}{5}.
$$

To prove the bound, take a probability vector $p$ and a zero-sum variation $\delta$ on its positive support. The input Fisher quadratic form is $F=\sum_i\delta_i^2/p_i$. At fixed $q$ put $m=\sum_i p_i z_i$. Subtract $m$ inside the numerator and apply Cauchy–Schwarz. The output form obeys

$$
\frac{(\sum_i\delta_i z_i)^2}{1-m^2}
\le F\frac{\sum_i p_i z_i^2-m^2}{1-m^2}
\le F\sum_i p_i z_i^2 .
$$

For $|m|=1$ the verdict is constant on the support and contributes zero. Averaging over requests gives at most $\eta F$.

Integrate along $p_t=Q+t(P-Q)$ with $\delta=P-Q$. With natural logarithms the second derivative of $D(p_t\|Q)$ is $F_t$ on the open segment. The divergence and its first derivative vanish at zero, so $D(P\|Q)=\int_0^1(1-t)F_t\,dt$. The same identity holds for the outputs. Finite divergence requires $P_i=0$ wherever $Q_i=0$. Omit identically zero coordinates and take the limit from below at one, allowing vanishing final probabilities.

For sharpness take $Q$ balanced on a maximizing antipodal pair and shift mass $\epsilon$ between its two entries. At balance $m=0$ for every request and both inequalities are equalities. The divergence ratio tends to $\eta$ as $\epsilon$ tends to zero. Thus $\eta=1/3$ exactly when the six axes have equal total probabilities.

## 2a · All distant replies together

Consider a fixed finite directed acyclic graph with one source $B$ of finite entropy. Each other vertex chooses a direction as a function of its parents' outputs, then uses the channel above with uniform axes. Private random tapes are independent of each other and of the source. The source and each page have at most three successors. Every path from the source to a disclosed page crosses at least $d$ comparison vertices, counting the disclosed page itself.

For the joint disclosure $T$,

$$
I(B;T)\le H(B)s_d,\qquad s_0=1,\qquad
s_{d+1}=1-(1-s_d/3)^3 .
$$

Use the site percolation argument of [Polyanskiy and Wu, Theorem 5](https://arxiv.org/pdf/1508.06025#page=9). Remove the last disclosed vertex $v$ in a topological ordering. Write $R$ for the remaining disclosure and $A$ for the parents of $v$. Since $R$ contains no descendant of $v$, conditioning on $R$ leaves its fresh channel unchanged. Apply the divergence bound to the input law conditional on $B,R$ against that conditional on $R$, then average. Data processing through the input selection and the chain rule give

$$
I(B;R,v)\le \tfrac23 I(B;R)+\tfrac13 I(B;R,A).
$$

Open each comparison vertex independently with probability $1/3$. The probability of an open path from the source to the disclosure satisfies the same recursion with equality, by conditioning on $v$. An empty disclosure gives zero and one containing the source gives probability one. Backward induction proves the information bound with this path probability in place of $s_d$.

An open path to the disclosure requires an open prefix of length $d$. For each successor, failure to continue through it is a decreasing event in independent site bits. Such events have joint probability at least the product of their probabilities, even when paths merge. Indeed, condition on one bit and induct on the remaining bits. The two conditional probabilities of any pair move in the same direction with the bit, giving nonnegative covariance. Repeat for intersections. A successor opens independently of its descendants, so the probability of extending through it for $d+1$ steps is at most $s_d/3$. This proves the recursion as an upper bound.

The reciprocal increments $1/s_{d+1}-1/s_d$ are at least $1/3$ and tend to $1/3$. Hence $s_d\le3/(d+3)$ and $d s_d\to3$. Sharpness of the one-page constant does not imply attainment of the circuit bound.

Depth counts comparisons, with no conversion to elapsed time. The bound excludes extra announcements, observable timing, direct parent copies and access to probe randomness. Even revealing the request before input selection changes the problem. Choosing $i=q$ or $i=-q$ then sends one bit perfectly.
