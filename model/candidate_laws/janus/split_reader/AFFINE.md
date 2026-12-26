# Can one record answer a later question?

**Janus v1 · 2a · Observer measurements.** Home 0 receives one of twelve
directions with equal chances. Home 1 gets a record before learning which
of the six opposite pairs contains the direction. It then guesses which end
was used. With the mixture rule below the best possible success rate is
**80.90%**, even if the record must include one exact Janus reply.
Two distinct axes cannot both have exact fresh replies in that record.

This is a finite bound on proposed instruments. The twelve directions and
the rule for mixing preparations are supplied. The construction attaining
the bound is a probability table. It makes no claim of a native run.
The final law remains open.

## What the record can distinguish

Write the unit vertices of the icosahedron as $\pm v_i$ for $1\le i\le6$.
For any preparation lottery with mean $r$, the [fresh page](../MEASUREMENTS.md)
at request $q$ has verdict $w$ of mean $q\cdot r$. The two sign pairs
giving each verdict $w=xy$ are equally likely. The requests span three dimensions, so two
lotteries agree on all fresh pages exactly when their means agree.

Require those lotteries to agree on the **whole** record. Mixing lotteries
mixes their output probabilities, so each outcome probability is affine
in $r$. For a finite record with outcomes $z$ this gives

$$
P(z\mid r)=a_z(1+b_z\cdot r),\qquad
\sum_z a_z=1,\qquad \sum_z a_z b_z=0,\qquad
b_z\in D=\{b\mid |b\cdot v_i|\le1\text{ for every }i\}.
$$

Here $a_z=P(z\mid 0)$. A zero weight vanishes on every opposite pair
and can be dropped. The inequalities impose positivity on the twelve
inputs and hence on all their mixtures. Positivity on the entire qubit
ball, as in the qubit refinement argument, would be stronger.

## The twenty corners of the dual

A corner of $D$ needs three independent tight inequalities. The plane
$b\cdot r=1$ then supports the icosahedron at a triangular face. Conversely,
for each face with vertices $u,v,w$ and common dot product $t=1/\sqrt5$,
the unique solution of the three equalities is

$$
b=(u+v+w)/(1+2t).
$$

The three vectors are independent since their Gram eigenvalues are
$1-t,1-t,1+2t$. Each of the remaining three axes has projections on
$u,v,w$ of magnitude $t$ with mixed signs. Equal signs would give, after
orienting that axis, four vectors with common dot product $t$. Their Gram
matrix has positive eigenvalues $1-t$ and $1+3t$, impossible in three
dimensions. Thus the six absolute projections of $b$ are three ones and
three copies of $t/(1+2t)=\sqrt5-2$. This proves feasibility and accounts
for all twenty corners.

## Guessing the end

Given $z$ and the revealed pair $i$, the two conditional probabilities
are $(1\pm b_z\cdot v_i)/2$. Choose the likelier end, breaking ties
either way. Averaging over the six pairs gives

$$
P_{\rm guess}=\frac12+\frac1{12}\sum_z a_z\sum_i |b_z\cdot v_i|
\le \frac{1+\sqrt5}{4}.
$$

The inner sum is convex, so its maximum on the bounded polytope occurs
at a corner. Equal weights on all corners attain the bound by opposite
pairing. To keep one exact reply at $q$, use equal weights on just the
five corners with $b\cdot q=1$ and their opposites. The first five average
to $q$ by rotation about $q$. Report $w=b\cdot q$, draw a fair independent
$x$ and set $y=xw$. This gives the full fresh page. With that page alone
the two slopes are $\pm q$, giving $(7+\sqrt5)/12$ success.

## More than one request

Include any random choices of answers in $z$ by splitting outcomes with
input-independent coins. An exact verdict $s$ at $q$ has zero probability
on $-sq$. Hence each outcome reporting it must satisfy $b_z\cdot sq=1$.
For two distinct axes $q,q'$ the signed vertices $sq,s'q'$ must lie on
one supporting face. They are adjacent, forcing
$ss'=\operatorname{sign}(q\cdot q')$. Their means would then agree up to
sign on every input, which fails at $r=q$. Parallel requests can share a verdict
with the appropriate orientation. Successive v1 pages use updated inputs.

Suppose all six requested means are reduced to $\eta v_i\cdot r$ with
$0\le\eta\le1$. Using the requested verdict as the guess succeeds with
probability $(1+\eta)/2$, so $\eta\le(\sqrt5-1)/2$. The uniform twenty
corners attain equality. Answer with $\operatorname{sign}(b\cdot v_i)$.
Opposite corners cancel the constant term. Rotation about $v_i$ makes
the slope parallel to it, and its component along $v_i$ is the average
absolute projection, $(\sqrt5-1)/2$. Fair sign splitting gives each
page as above. Diluting with fair verdicts covers every smaller visibility.

[Copying measured signs](PATCHES.md) can preserve them exactly. Sending
the input label itself would even give perfect guesses, but equal mixtures
on two different opposite pairs would then have disjoint records despite
identical fresh pages. A proposal to transfer such a label must count the
extra distinction it gives the reader.
