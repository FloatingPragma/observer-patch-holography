# Can two local clocks separate a relay's own wait from a round trip?

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This OPH-09 test moves the [two hands](WAIT.md) to each home. The two clocks have independent tickets. No address, mark time or opening log enters the terminal score.

## 1 · Substrate

Use the [matching](../odds.py) on both sizes. The lower address sends one mark to the higher along the matched contact. The two remaining gateways carry the two clock comparisons, in cyclic order after the matched one. Each home advances both its hands together from its own two ordinary reports, using the same activation test and turns as before. References and sharp challenges get fresh indexed tickets. Use marker port 0 and idle port 3 with identical input and request in each case.

On sending the mark start the sender clock. On receipt the relay takes one local opportunity. If this gives an advance it takes a second opportunity before reflecting. Otherwise reflect at the next chance. Thus the delay $D$ is one or two and depends on a reading taken during the wait. The relay challenges both hands on reflection. The sender challenges on return. After a challenge issue ordinary repeats. Keep every page through coverage and last receipt.

The fair first sign of the outgoing mark chooses when the relay starts its hands. Positive starts them at receipt. Negative starts them only at reflection, missing the entire wait. The same ordinary reports determine when to reflect in both cases. The sender's length distribution must agree in the two arms. The relay's challenge must be able to distinguish them.

## 2a · Blind scores

Let $p=(3+1/\sqrt5)/4$. Use the [terminal decoder](wait_reader.py) with horizons four and two for sender and relay respectively. Compute one score from each pair of terminal signed ports for any function $f$ of the local activation count. Represent the constant $f(0)$ directly and apply the decoder to the remaining values. Call this operation $D_A(f)$ or $D_B(f)$. Write $a,b$ for the unobserved counts, $A=D_A(a/p)$ and $B=D_B(b/p)$. Use four scores.

| Score | Receipt start | Reflection start |
| --- | ---: | ---: |
| $A$ | $3+p$ | $3+p$ |
| $A-B$ | $2$ | $3+p$ |
| $D_A((1+(t-1)/p)^a)D_B((1+(1/t-1)/p)^b)$ at $t=6/5$ | $t^2$ | $t^3(1-p+pt)$ |
| $D_A((a^2-(1-p)a)/p^2)+D_B((b^2-(1-p)b)/p^2)-2AB-4(A-B)+4$ | $0$ | $1+3p$ |

The last two forecasts follow by compensating the relay's stopped Bernoulli process. If its recorded wait is $W$ and the remaining travel and unrecorded delay take $T$ opportunities, the sender runs for $T+W$. Its first factor in the third score has conditional mean $t^{T+W}$. The second cancels $t^W$ in expectation even at a bounded stopping time. This assumes independent sender trials and a fixed $T$ or one decided before the relay clock starts independently of its future innovations. The last score follows by differentiating twice and forming the second moment around two.

## 2b · Comparisons and limits

Pool 1,536 releases of 20 homes from seed 39500000 and 128 of 80 homes from 39600000, with service order the seed modulo three. Use all matched pairs, grouped by the first mark sign. Condition on arm membership. For the eight means use simultaneous 95 percent Bernstein bands. Take the score range and the greatest second moment over all count pairs under the two independent terminal detectors. Use the latter for a variance bound $v$. With $N$ trials, $l=\log(320)$ and $c=\mathrm{range}\,l/(3N)$ the radius is $c+\sqrt{c^2+2vl/N}$.

Require all eight forecasts in band and disjoint intervals between arms for each of the last three scores. Otherwise retain the corresponding ambiguity. Check both readings of each mark, the independent replay of all pages and all three schedules at the first preparation of each size. The results are in units of local opportunities. The final readings cannot split transit from an unmarked delay. No propagation speed, proper duration or mass is supplied by these tests.
