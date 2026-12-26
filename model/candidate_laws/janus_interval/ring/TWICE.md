# What does one more exchange buy?

**The shape error falls from 7.35 to 2.50 percent on eighty homes.** This is a calculation of the largest relative error in modal variance after allowing one common scale. The receivers lose one observation and need 2,880 additional transmitted digits per release. Twenty homes run out of messages before anyone can read the field.

This is Janus Interval with a new preparation. Janus is the reference candidate and the final law is open. The [first preparation](PRIME.md) defines the measurements, area convention and proposed response gain. The two small spectra were known before this test.

[Plan](TWICE_PLAN.md) · [Local operation](twice.py) · [Forecast](prepare.py) · [Receipts](twice.json) · [Checks](test_twice.py)

The [fourth moment audit](FOURTH.md) shows a cost beyond the relay count. The predicted expectation of a positive operator would be negative on all 120 pairs under the proposed identification.

## 1 · Substrate

Use both directions of the [ring step](README.md) $U$ and set $H=(U+U^T)/2$. Each directed contact contributes the change of request sign $s$, the opening first report $x$ and its verdict $w$. Put $b=(s-x)/2$. Prepare

$$
\eta=\frac{3s+3x+w+4H^2(s-x)}6
    =\frac{5s+x+w+2(U^2b+U^{-2}b)}6 .
$$

The second expression uses the two ring exchanges. Each side keeps the incoming forward value and the outgoing reverse value. Reflect each list about its own mean. After two exchanges add the forward value and the reverse value on the same directed contact. No later memory filter acts on a kick.

The first two lists have integer entries in $[-m,m]$ after multiplying by $15^j$ with $m=45^j$ and $j=0,1$. Pack a pair as $(2m+1)u+v$. The balanced remainder recovers $v$. At receipt six the new directed value has denominator dividing $6\cdot225$ and magnitude bounded by $(7+4\cdot9)/6$. Allow one later kick of magnitude two. At $k$ further reflections the integer numerator is bounded by $49\cdot225\cdot45^k$ at denominator $6\cdot225\cdot15^k$. Each reflection increases the magnitude by at most three. On eighty homes this costs 63,360 extra transmitted digits. The shorter schedule on twenty uses 3,600.

## 2a · Observer measurements and effective fields

Averaging a directed list by $H$ averages both its incoming and outgoing means by the neighbouring average $P$. Indeed the new entry from $i$ to $j$ is the incoming mean at $i$ plus the outgoing mean at $j$ minus the entry from $j$ to $i$. Averaging over either endpoint cancels two terms. Each additional application extends the range of comparisons.

Write $z=\beta^2$ for the squared mode cosine of $P$. The coefficient vectors $(3,3,1)$ and $(4,-4,0)$ are orthogonal with squared norms 19 and 32. The fresh sign triples have unit covariance. The directed covariance $(19I+32H^4)/36$ commutes with the free step. Thus the [earlier positivity test](PRIME.md) applies with

$$
g(z)=(19+32z^2)/36,\qquad R(z)=2\sqrt{1-z}\,g(z).
$$

In this test $R\ge1$ permits a positive ordered second moment and equality gives the quiet power. The [polynomial check](test_twice.py) counts real roots of $R^2-1$ and $R^2-1.073^2$. Both counts are zero on $[0,3/4]$. The worst excess lies between 7.2 and 7.3 percent there. The best affine majorant on this interval is the earlier secant. Its worst excess exceeds 16 percent.

### Why these integers?

Restrict the preparation to a local triple and its twice averaged counterpart, with orthogonal integer coefficient vectors and common denominator $d\le6$. For squared lengths $A,B$ the power is $(A+Bz^2)/d^2$. Require positivity and minimize the largest excess over the interval. Any competitor within the above upper bound needs $d^2/2<A<d^2$ and $B<2d^2$ by the endpoints. Equality at the lower end fails because the ratio decreases at zero.

Testing just $0,1/5,1/2,3/4$ leaves $(d,A,B)=(6,19,31),(6,19,32),(6,19,33)$. A sum of three integer squares cannot be seven modulo eight, excluding 31. Increasing 32 to 33 strictly increases the ratio at every positive point, including the maximizer for 32. This proves optimality of the power in the stated class. Other preparations remain possible.

| Homes | Largest excess | Mean squared error | Worst error with free scale |
| ---: | ---: | ---: | ---: |
| 20 | 0.037016 | 0.000655 | 0.014327 |
| 80 | 0.059358 | 0.001118 | 0.024981 |

Both rows use the calculated spectrum. There is no measured power on twenty homes. On eighty, the 98 releases gave mean degree weighted power 23.826 at receipt eight after centring, against 23.617 with a standard error bound of 0.536. After one neighbouring average the corresponding values are 4.571 and 4.375 with bound 0.178. The [sign calculation](PRIME.md) gives these bounds for ideal independent launches. The aggregate statistics cannot verify a few percent of accuracy in each separate mode.

## 2b · Shared predictions

At receipt six the eighty homes finish preparing the field. The reader uses only the first two words per home on the supplied contact chart. Apply $P^2$ to each of the two columns of the contrast $s-x$, combine with the local columns and propagate by the field equation. Include the signed local change when applied. Each observer instead reads its own two relays at eight, ten and twelve. The last receipt gives no angular reply.

| Intervention | Means predicted | Changed from silence | Angular answers | Exclusions with first preparation | With silence | With reversal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| None | 11,520 | 0 | 2,560 | 143 | — | — |
| Eight | 29,520 | 2,438 | 6,560 | 327 | 5 | 17 |
| Ten | 29,520 | 480 | 6,560 | 388 | 0 | 0 |

All 70,560 readings agreed exactly, counting every copy. The angular test excluded no observed answer with the new prediction. The comparison with the first preparation uses its predicted columns aligned at six. Most angular replies permit several explanations. The controller increased the sum of squares 69 times and decreased it thirteen times, with the change fully accounted for by the two altered entries. Four twenty-home releases ended without a prepared measurement. Each size gave identical books on the first passive seed in three schedules.

### The next refinement still defeats this preparation

The [earlier two corner bound](ORDER.md) gives $\beta\ge15/17$ at subdivision $K=4$. That alone cannot decide this case because $R((15/17)^2)>1$. Instead assign heights $2,1,-1,-2$ to the four distance layers from one vertex on the original icosahedron. Extend linearly over every subdivided triangle. The antipodal difference has zero degree weighted mean. On the original graph the squared norm with degree weights is 90 and the sum of squared edge differences is 50.

The latter remains 50. In each original face and direction there are $K(K-1)/2$ interior edges and $K$ half-weight boundary edges with differences divided by $K$. For any affine height on a triangle, the sum of its three squared vertex values equals three times the area average of its square plus a quarter of the sum of its three squared edge differences. Sum over the fine triangles and then over the original ones. The norm is $K^2(90-50/2)+50/2$. Thus the largest nonconstant mode obeys

$$
\beta\ge1-\frac{50}{65K^2+25}.
$$

At four this gives $203/213$. The ratio is already below one at its square and decreasing thereafter. This excludes the same gain on that refinement, by a graph calculation. [A family of longer preparations](ENVELOPE.md) addresses the interval problem with a quantified cost.

## Replay

Use the [pinned environment](../README.md#replay). Python settles the local books. The independent [Collider calculation](collider.mjs) uses two direct averages for the prepared value and checks the transmitted digits and authored pages.

~~~sh
python -B -m model.candidate_laws.janus_interval.ring.prepare --spread
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/ring
node model/candidate_laws/janus_interval/turn/collider.mjs "$LDC/docs/kernel" --rings-only
~~~
