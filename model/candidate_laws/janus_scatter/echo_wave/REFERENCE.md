# A reference carried by the wave

**Janus Scatter · echo experiment · 2a and 2b.** A record at four transfers disagrees with every mixture of zero and eight under the common response below. The [earlier test](PHASE.md) needed the attenuation to exclude this mixture. Here the observers estimate the gain from the part of the wave that does not rotate. The comparison still cannot time a wait between transfers. The final law remains open.

[Plan](REFERENCE_PLAN.md) · [Reader](reference.py) · [Independent projection test](test_reference.py) · [Readings](reference.json)

## 2a · What stays fixed?

Use the exchange $S$ of the 240 slots recovered in the [survey](RETURN.md). Let $L$ repeat each home value on its three slots. The lossless part of the echo is $U=S(2LL^\top/3-I)$. If $Uv=v$ then $v+Sv=2LL^\top v/3$. This sum is constant on each triple and equal across each contact, hence constant on the connected chart. After removing the global constant, $v$ is antisymmetric on contacts and sums to zero on every triple. Conversely each such circulation and the constant are fixed.

There are 120 independent antisymmetric slots. Zero divergence imposes 79 independent equations since a home potential with vanishing differences is constant. Including the constant mode gives rank 42. With $D=L-SL$ and the all-ones vector $\mathbf1$, the orthogonal projection is

$$
P=\mathbf1\mathbf1^\top/240+(I-S)/2-D(D^\top D)^+D^\top .
$$

The last term removes the directed differences. The reader proposes a rational matrix with denominator 369600 and checks symmetry, idempotence, trace and $UP=P$ by integer arithmetic. The test reconstructs the kernel of $U-I$ separately.

## 2b · Testing a wrong clock reading

As in the [phase test](PHASE.md), $x$ contains the opening arrivals and $b$ the fresh B verdicts, compared by author and slot. Let $Q$ sum the two orthogonal plane projectors for home eigenvalues $1,-1$. Compare

$$
A=b^\top P x/42,\qquad Z=b^\top U^4Qx/24,\qquad Y=Z-(17/81)A .
$$

Conditional on an external count $K$ and gain $a$, assume $\mathbb E[bx^\top\mid K,a]v=aU^Kv$ for every vector $v$ in the three spaces. The echo law gives this cross-moment from fair independent opening signs. Then $A$ has mean $a$. The mean of $Z$ is $a$ times the average cosine of $(K-4)\theta_\lambda$ over the two modes. For zero and eight both cosines are $17/81$. Every mixture of these counts gives zero conditional mean $Y$, even with a different gain in each release. The ordinary four-transfer forecast is $(64/81)d(3/5)^4=0.04579$ to five decimal places.

Require independent releases and conditional variance of $Y$ at most $v=1.8(1/24+(17/81)^2/42)$. This follows for the echo service from [the variance bound](PHASE.md) by orthogonality. Other proposed services must satisfy this condition too. With $z=\max(-1,.55Y)$, the numerator $1+z+z^2/2$ is nonnegative and at most the corresponding unclipped quadratic. Its mean under the mixture is at most $1+.55^2v/2$. Multiply the ratios to this bound. A product above 100 rejects the mixture with error probability at most .01 by Markov's inequality.

| Transfers used to select the panel | Mean fixed | Mean rotating | Mean difference $Y$ | Natural log product |
| ---: | ---: | ---: | ---: | ---: |
| 0 | .44843 | .10407 | .00996 | −6.25 |
| 4 | .05035 | .04684 | .03627 | 8.50 |
| 8 | .00571 | −.00493 | −.00613 | −15.20 |

Only the planned test at four crosses $\log 100=4.6052$. The other two panels are controls from the same releases. In all three comparisons the reader uses the fourth power without seeing the panel label.

For nonnegative common gain with positive mean, subtracting the individual rotating score at $t$ from $A$ gives a mean deficit $\mathbb E[a(1-\cos((K-t)\theta_\lambda))]$. Exact zero would force $K=t$ almost surely on releases with positive gain for the irrational angle $\arccos(1/3)$ and integer counts. The finite comparison excludes a specified alternative. It does not show exact saturation. Zero-gain releases make no contribution to these means and arbitrarily late rotations can approach the target.

## Replay

The panel uses 54300000 through 54301023, with no controller. Each release includes a matched positive service for checking routes. The two implementations compare complete books. The reader verifies both services and scores only reversal. Set OPH_REPLAY_KERNEL as in the [survey](RETURN.md#replay).

~~~sh
set -o pipefail
d=model/candidate_laws/janus_scatter/echo_wave
p=model.candidate_laws.janus_scatter.echo_wave
out=$(mktemp -d)/settlements
python -B -m "$p.panel" "$OPH_REPLAY_KERNEL" "$out" --reference
python -B -m "$p.reference" "$out" | diff "$d/reference.json" -
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_reference.py" "$d/test_barrier.py"
~~~
