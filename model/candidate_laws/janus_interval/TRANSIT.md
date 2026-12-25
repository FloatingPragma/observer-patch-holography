# Can a changed response act on a passing signal?

**In the product field the difference made by a probe is independent of every background.** The angular choices along the route can still change. This limits the meaning of the [two rate measurements](DERIVATION.md). They locate a change of apparatus. On their own they do not imply a change of propagation.

[Janus Interval](README.md) is a proposed relative of Janus, the reference law. The final law is open.

## 2a · A receiver can read the first change

Use the [reserved launches](TRANSIT_PLAN.md) on 80 homes. Give 69 just its own products, with the launch at position zero. From 0 to 69 the only shortest path is

~~~text
0 → 4 → 7 → 5 → 25 → 44 → 47 → 45 → 69
~~~

On each background the product stays positive throughout without the probe. With the probe it is first negative at position eight. Here are the choices of short and long response made as the first influence reaches each of the eight successive homes. The [receipt](transit.json) records the receiver's full product and response sequences.

| Background | No probe | Probe at 0 |
| --- | --- | --- |
| Empty | LLLLLLLL | SSSSSSSS |
| 6 and 9 | LSLLSLLL | SLSSLSSS |
| 6 alone | LSLLSLLL | SLSSLSSS |

## 2b · Compare the intervening reports

The [six settlements](transit.py) use matched draws. Change the background from empty to marks at 6 and 9. Both with and without the probe, 0 and 69 retain their own products and signed directions throughout. The choices along the path change at 7 and 44. The marks are visible in other reports. In particular the experiment does not equate complete books. The single mark at 6 already gives the same path and receiver readings in the table.

The launch-to-position map $B_j$ for product bits satisfies

$$
B_{-1}=B_0=I,\qquad B_{j+1}=B_{j-1}+L B_j .
$$

Thus it is linear, with $B_j$ a monic polynomial in the binary Laplacian $L$ of degree $j$ for $j\ge0$. At a distance of $j$ contacts the leading coefficient counts shortest paths modulo two. No smaller power reaches that far. This gives the arrival at eight and also explains how competing paths can cancel at first contact. The clock setting at the receiver need not read eight short responses.

For any launch $x$ and probe $p$ the difference $B_j(x+p)+B_jx=B_jp$ is the same. Even if every observer pools the differences, the product response contains no information about the background. The [test](test_transit.py) checks this on every author and position in the six releases. That comparison requires multiple preparations. It is separate from the direct reading at 69. A physical metric, a transit time in that metric and a comparison with gravity remain open.

## 1 · What is forced without another input?

Keep the same two-column update $z'_h=z_{\mathrm{prior},h}+f(k_h)$, where $k_h$ is the number of neighbours currently disagreeing with $h$. Require the same isotropic rule at every home, no action on agreement and conservation of total product parity relative to the prior column on every input. These assumptions allow the home to consider all three contacts together.

- With one marked home the disagreement counts away from zero are one 3 and three 1s. Hence $f(3)=f(1)$.
- Mark two homes at distance two with one common neighbour. The counts are two 3s, one 2 and four 1s. Hence $f(2)=0$.

Both charts have such a pair. With $f(0)=0$ this leaves only inaction and $f(k)=k\bmod 2$. The latter conserves parity because every disagreement is counted twice. Both rules have a linear product response. A different selection of angular questions after this decision cannot change that conclusion.

**A constraint for the next design.** If the desired observation is a change of the difference field with the background, the update must use another input or relax an assumption. More generally, if changing each single launch bit always gives the same response difference on every background, sum those differences along a path from the empty launch to any launch. The response is affine. A nonzero mixed difference of two distinct launch bits on some background is therefore necessary and sufficient for a departure from that class.

For example, consider one reversible bit per contact updated only from the disagreement bit, with no change on agreement. Its only nontrivial reversible update toggles it on disagreement. Require the first disagreement to act and quiet contacts never to act. A fixed deterministic output can then only act on every disagreement or on alternate ones starting with the first. The latter is the [Carry mechanism](../janus_carry/law.py) with the opposite initial phase. This is a restriction on a future design. It gives no evidence that one bit establishes a physical interaction.
