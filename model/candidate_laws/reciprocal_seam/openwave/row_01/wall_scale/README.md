# Does equal work at several boundaries select a whole charge?

[Can reversible repair select the price?](AUTONOMY.md) A Level 4 example tests the extra premise with a different split.

**Every unequal split keeps the same eight most expensive patterns.**
One comparison does distinguish the two whole assignments. In either,
the stationary electric work at the peak equals the work just before
opening. With quarters the peak is lower by 153/880. Nothing in the
ordinary repair requires that equality.

## A common balanced preparation

Reuse the [four openings and 26 links](../../row_02/ring_reference/walls/README.md)
around Level 202 footprint 79044661257994. Add 1553752000 to each address.
The archive supplies enrollment and service order. This follow-up uses
fresh replicas with exterior connections parked. It was designed after
seeing the first prices.

Let the colour response be 1, vacancy 0, double −3 and weak responses
$-3t,-3(1-t)$ for any real $t$. The original four upper spectators
contribute $-12t$, so demanding absolute balance there would already
select $t=0$. Empty all four bypass seats. Now 970 would open to 1017
at dependency rank 24 before reaching 973 at 26. Reverse the initial
double and vacancy on **970–973** alone. This removes the competing
opening. Exactly the same four edges can open, in either service order
on disjoint edges. Four doubles and twelve colours balance for every
split. Use the **same** zero-circulation opening field throughout.

## What the observers can tell

Include both outcomes of each coin. A bit $b_i=1$ means label 5 finishes at the
second rim site of pair $i$, including the reversed pair. Each word
has probability 1/16. Start a five-owner window at 688, 973, 1020 or
1018, counting all links leaving it. Its outward sum is
$3(1-2t)(b_{i+1}-b_i)$ with cyclic indices. Each of the other sixteen
starts reads zero. The four signed readings sum to zero. Opposite
boundaries thus survive at every unequal split. Quarters give **half**
the original magnitude and equal halves erase the boundaries.

For the stationary gradient $E$ use the [c4 convention](../../../SPEC.md#declared-construction)
$W=E^T E/36$. On matched copies the four opening contacts alone suffice.
Multiply each actual signed write by the sum of the stationary readings
there before and after, add and divide by 36. The difference between the
raw and gradient changes is a circulation orthogonal to both gradients.
This compares stationary terms, excluding radiation and apparatus work.

Write $p_b$ for the [original excess](../../row_02/ring_reference/walls/readings.json)
and $P=27/704$ for its maximum. The new opening costs $1559/1980$.
The exact prediction is

$$
W_t(b)-W_{\rm before}
=\frac{51}{55}t(t-1)-(P-p_b)(1-2t)^2.
$$

To see the scaling, write $y_i=t+(1-2t)b_i$. Relative to the old
0000 baseline the four raw writes are $3y_i$. Project onto gradients
and let $M$ be that projection restricted to the four contacts.
The work is quadratic in $y$, with quadratic term $y^T M y/4$.
On binary inputs the excess is the original sum of pair prices times
$(b_i-b_j)^2$. Subtract this same polynomial in $y$. The remainder
vanishes on all binary inputs, so it is a sum of $y_i^2-y_i$ terms.
They all equal $t(t-1)$. Their coefficients sum to
$\sum_{ij} M_{ij}/4=681/880$ by evaluating the quadratic part on
the all-ones vector. The reversed opening has the old 0100 price $P$.
Subtracting it gives the displayed result.

In particular **0010 alone** attains the peak for every $t$, as do
all words with $b_2\ne b_3$. At halves all sixteen tie. Equality
with the opening forces $t=0$ or $1$ in the exact model. With work
error $\epsilon$ on this difference, a null only bounds
$|t(t-1)|\le55\epsilon/51$. The deployed charge table supplies the
null. These windows have a different current assignment from the
single weak stock, and choosing a boundary as the unit would hide
the half-size control. This supplies no independent selection for OW-01.

## Reproduce

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
From RER, omit the Collider argument for the deposited ranks and prices.
With it, the [replay](check.py) verifies both rank copies, enrollment
and the Collider columns. The [tests](test_walls.py) independently
remove the three circulations.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.wall_scale
.venv/bin/python -B -W error -m "$m.check" --collider ../large-defect-collider
.venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true --pyargs "$m.test_walls"
~~~
