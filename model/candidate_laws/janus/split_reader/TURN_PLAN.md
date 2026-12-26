# Can a single direction retain a turn?

**2a · Janus v1.** The [return experiment](../TWO_LISTS.md) asks whether a reused list could explain the pages. A return along the first axis is blind to a turn perpendicular to it. Use every ordered triple instead. Test the positive and negative middle verdicts separately. The final law remains open.

## Before the new settlements

Run the [pinned Collider](../pinned.mjs) on 2,048 ordinary 80-home spheres, seeds 44130000 through 44132047 inclusive. Read the [full signed records](books.mjs) at homes 0 and 79. Require agreement. Count each author once. Compare the first and last books with the independent Python law. Save the aggregate SHA-256 and integer counts.

Let $u,q,v$ be the three requests, in order, and $w_1,w_2,w_3$ the verdicts. Use the [frozen Gram table](forecast.json) with unit diagonal, distance two giving $1/\sqrt5$, distance four giving $-1/\sqrt5$ and opposite entries $-1$. Orient labels 0,1,4 positively. This supplies a convention for a signed turn in response space. It gives no physical bearings.

1. For $w_1=s$ and $q=\sigma u$ with $\sigma=\pm1$, count disagreements $w_2\ne \sigma w_1$. With none among $n_s$ trials use the one-sided upper bound $1-(1/120)^{1/n_s}$ for the conditional error probability $\delta_s$. Any disagreement refutes the exact repeat prediction. An empty group fails the test.
2. On **all** $N=163840$ triples score $9w_1w_3\,1_{w_2=s}\,X$ for each sign and each of the two weights
   $U=u\cdot v-(u\cdot q)(q\cdot v)$ and $D=v\cdot(q\times u)$. Each mean has half-width $9\sqrt{2\log(240)/N}$. Janus predicts zero throughout. The $D$ score vanishes on every return to the first axis, hence the need for other triples.

These are simultaneous bounds at 95 percent by a union bound over six tests. Use independent author tapes across homes and releases in the random preparation model. The replay itself is deterministic. The two readers verify delivery and add no independent draws.

## Predictions that agree on adjacent pages

Consider two alternatives, one for each $X$. Leave the first two pages unchanged and give the third verdict conditional mean

$$
w_2(q\cdot v)+\tfrac14 X(w_1-w_2 u\cdot q).
$$

Split its two signs fairly. At parallel last requests the additional term vanishes. Otherwise the absolute mean is at most $1/\sqrt5+1/2<1$. The first verdict is fair at each request. Conditional on $w_2$ and the settings its mean is $w_2 u\cdot q$, so the correction averages to zero. This preserves even the signed adjacent pages, including every repeat.

Both signs of the matching score now have mean $1/5$. Indeed the change in the conditional signed product including the middle indicator is $X(1-(u\cdot q)^2)/8$. Where $X$ is nonzero this bracket is $4/5$. Uniform independent requests give $\mathbb E U^2=\mathbb E D^2=2/9$ and $\mathbb E UD=0$. Keep every interval and report which alternatives it excludes. Neither control is a claim about a new settled law.
