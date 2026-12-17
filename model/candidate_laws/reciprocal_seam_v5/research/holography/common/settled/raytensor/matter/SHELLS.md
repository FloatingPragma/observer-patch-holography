# One complete cone still leaves ten free curvature entries

**2b · Exact obstruction for the angular reader.** Fix an event O, every registered bearing and every shell label in its chart. Even knowing the entire induced metric on every shell, including the initial null cone, allows an arbitrary symmetric change in the central Einstein tensor. This is a freedom of the metric extension with those observations. It does not assume the field equations. [Symbolic verification and curved-chart control](test_shells.py)

**2a · Which data are kept?** Use the [same v5 comparison](../SCREEN.md#2a--one-event-for-every-shared-reading) at the registered Level 202 fork 204, job `20261216-v5-r13952-02`, shot 0, [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Preserve every label, angular length comparison, solid angle, mask and source count. Keep the same marked events along the first cone generators. No equality of affine parameters, physical radial separations, return times, travel between shells or neighbouring light cones is imposed. The controls below are local mathematical alternatives, independent of the number of program repetitions.

## Construction

Use normal coordinates $Y$ for a given smooth metric at O, with $\eta=\operatorname{diag}(-1,1,1,1)$. Let $\sigma=Y^t\eta Y/2$. Consider the **labelled** shells $\sigma=\text{constant}$, including arbitrary angular subpatches in tilted rest planes through O. This also works in the [de Sitter projection coordinates](../COMPLETION.md) with $s^2=1-2\sigma$, since the same origin metric and shell labels apply. Level sets are fixed by the registration. Their identification with equal proper range in the changed metric would be additional information.

For an arbitrary symmetric matrix $Q$ put
$$
 A=Q-\tfrac13\eta\operatorname{tr}_\eta Q,\quad
 \beta=(AY)_i\,dY^i,\quad
 \tilde g=g+\chi\,d\sigma\odot\beta .
$$
Here $\odot$ is the symmetrized tensor product with the factor $1/2$. Use a smooth cutoff $\chi=1$ near O, supported in a sufficiently small neighbourhood. The addition is $O(|Y|^2)$ so the metric stays Lorentzian even for large fixed $Q$ by shrinking the neighbourhood. Every pair tangent to a shell annihilates the addition **exactly**. Its value and first derivatives vanish at O.

On $\sigma=0$ the radial field $Y^i\partial_i$ is orthogonal to the entire tangent space of the cone by the normal-coordinate Gauss lemma. This property is unchanged. The same hypersurface is null for both metrics and has the same degenerate direction. Its null normals follow unparameterized null geodesics since the gradient of the squared norm of a null defining covector is normal on the hypersurface. Thus one outgoing cone before caustics has the same marked generators, their directions at O and the induced areas. This remains true covering the vertex by continuity. In general the affine and proper clock calibrations change.

## What changes

In the chart write $h=\tilde g-g$. At O,
$$
 h_{ij,ab}=\tfrac12(\eta_{ia}A_{jb}+\eta_{ib}A_{ja}
                    +\eta_{ja}A_{ib}+\eta_{jb}A_{ia}) .
$$
The quadratic connection terms cancel. The Ricci difference is exactly
$$
 \tfrac12(\partial^a\partial_i h_{aj}
          +\partial^a\partial_j h_{ai}
          -\partial^a\partial_a h_{ij}
          -\partial_i\partial_j\operatorname{tr}_\eta h)
 = A_{ij}+\tfrac12\eta_{ij}\operatorname{tr}_\eta A.
$$
Consequently
$$
 (\tilde G+\Lambda\tilde g)-(G+\Lambda g)
 = A-\eta\operatorname{tr}_\eta A=Q
 \quad\text{at O}.
$$
The identities are exact in the size of the perturbation because the inverse metric and first derivatives at O are unchanged. No uncertainty in the first-cone labels is needed. The [tests](test_shells.py) contract all ten symbolic entries and separately difference a curved metric at finite amplitude.

One can use separate perturbations of opposite sign in two preparations when testing the odd source response. If the [conformal pairing](REVERSAL.md) is imposed instead, perturb the common metric $\hat g$ and keep $\phi$ fixed. This preserves that pairing, both shell restrictions and all local ratios, while changing the canonical Einstein equation at O. The even clock measurements detect this change.

**What breaks the ambiguity.** The [small-cone clock](POLE.md) compares successive emissions at fixed measured area. Its tip reading changes by the contraction of the trace reversal of $Q$. Ten independent normals therefore detect any nonzero $Q$ in the ideal limit. The [fixed-volume measurement](BALANCE.md) also changes. Events registered by proper volume require a fresh matching when volumes change. The construction does not preserve these additional records. It identifies why a proof using only the angular entropy reader cannot discharge the physical calibration even when all its screen statistics are exact.
