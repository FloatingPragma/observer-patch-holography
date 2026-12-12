# Same clock rate on unequal faces

At [faces 16875240–16875241](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/16875240-16875241/0) the first owner 1559681541 received the upper stock and 1559681543 the lower at shot 0. The strict contact contributes +3. Their signed field comparison with the other owners gives $X_0=-3$. This is the known catalogue opening reserved from the [clock calculation](../DESIGN.md). The circuit and later comparisons are follow-up simulations.

## Writing the whole difference

The [reader](read.py) uses the [OW-26 input checks and apparatus](../../../../row_26/catalogue_source/README.md) and [routing search](../../../../row_26/catalogue_source/route.py). The faces have 6 and 12 corners. The supported directed rims have 6 and 10 edges. For the primitive weights $u=(2,-1)$, take the first rim twice forward and the second once backward.

For an oriented rim edge $i\to j$, bring the upper to $j$ and lower to $i$. Exchange them on the edge. Transpose them back on the remaining path by walking from $j$ to $i$ and reversing all but the last swap. Each tour restores every label in $2n-2$ exchanges on an $n$-edge rim. Undo the approach after the repetitions. The first rim costs $4+2(10)+4$ bookings and the other costs 18. With free evolution parked, the [46 bookings](record.json) restore all 13 labels. Tracking each original label separately gives zero current coefficient on every edge for all 11 spectators, whatever their charges. The two remaining coefficients are $Cu$ and $-Cu$. Thus the two partner orders write $\pm3Cu$.

## Readings

The complete support satisfies $C^\top Cu=7Au$, with $A$ the diagonal corner count divided by six, $N=u^\top Au=6$ and $\|Cu\|^2=42$. At $Y_0=0$ and $\kappa=18$, the changes $(\|E\pm3Cu\|^2-\|E\|^2)/(2\kappa)$ are **10 and 11**. The mode energy is $1/168$. Updating $Y'=Y-X/3$ then $X'=X+7Y'/3$ gives the first five readings

$$
-3,\quad -2/3,\quad 59/27,\quad 811/243,\quad 4142/2187.
$$

On fresh matched copies with the c5 displaced vacuum, zero projected background and no retained path record, the lower arrival probability is $(1-V\cos(6Y/\kappa))/2$. With $\Omega=\sqrt{7(1-7/36)}$, $V=\exp[-9(7)N/(\kappa\Omega)]\simeq0.000144321614$. At opening this predicts **0.499927839193**. Relative to 38077–38078, the visibility is cubed while the angle per matched free record remains $\arccos(11/18)$. These are ideal probabilities. Resolving them in counts and identifying a proper clock or vacuum strength require independent evidence.

## Replay

The receipt pins release `20261203-electric-seams-v1`, run `level202-r7904`, its manifest SHA-256 and the input digests. The [tests](test_unequal.py) check direct exchange conjugation, interrupt the circuit, step the seam fields independently and integrate the phase distribution. Run from the repository root.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.catalogue.unequal.read | diff -u model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/catalogue/unequal/record.json -
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/catalogue/unequal
~~~
