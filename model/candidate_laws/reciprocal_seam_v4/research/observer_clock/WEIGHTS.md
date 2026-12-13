# Two electric preparations determine all 27 face weights

13 December 2026 · [Clock and comparisons](README.md) · [Exact calculation](weights.py) · [Records](weights.json) · [Less restricted response](action.py)

**Two single-tick comparisons suffice if the response is a weighted sum of the known face terms. One suffices if their relative weights are already supplied.** Each comparison reads all 105 electric seams. A single listener, additional ticks of one launch and direct magnetic measurements are different experiments.

Use the inherited [field instrument](../../../reciprocal_seam/SPEC.md#electric-seams) in the enrolled component of observer 0. Both owners of a seam compare signed readings, storing the lower address first. Match their initial and next commits under the declared calendar. Set the initial face readings to zero and prepare the signed electric pattern. Sum the known face circulations to make it, so every owner's initial divergence is zero. These are calculated preparations on the complete Level 1 chart of release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

Let C have one row per seam and one column per oriented face. With z = CᵀE, ask whether the observed drop y = E − E′ has the form

    y = C diag(w) Cᵀ E = C diag(z) w.

This [choice of class](../../../reciprocal_seam/openwave/row_29/forced_step/README.md) assumes the chart and the local quadratic response. The 27 positive weights are unknown. C has rank 26 and C1 = 0. The kernel therefore consists of constants.

## A sharp minimum for this apparatus

* Any one pattern has response rank at most 26. At a positive weight vector a sufficiently small perturbation in any null direction leaves all weights positive and all observed readings unchanged.
* For the first pattern take the faces at odd graph distance from face 0 in the dual graph. Add their oriented boundary currents. Every face has a neighbour of opposite parity along a shortest path, including the root via a child. At a given face the contributions to z from opposite neighbours have the same sign. Thus z has no zero entries. If a weight change leaves the report unchanged, its product with z is constant across faces.
* For the second pattern take the circulation of face 0 alone. The resulting curl has both zero and nonzero entries. A weight change invisible on this comparison must give constant product with the second curl. A zero entry makes this constant zero. A nonzero entry therefore fixes at least one weight. The first comparison then fixes all the others.

The exact stacked ranks are 26 and 27. The receipt gives each preparation, every response, the positive solution and a changed positive solution invisible on the first launch. On the second launch the changed minus original electric drop at 28→31 is −5/522. Absolute errors below 5/1044 in each of these two readings separate the pair. This is a resolution test for this rival. Identifiability of arbitrarily close weights here assumes exact reports.

## What the coefficient means

Only after solving for independent weights do we compare with the assigned face areas A. They give w = (1/9) A⁻¹ entrywise. If the profile 1/A was already fixed and only a scalar gain was unknown, one response at 0→3 on the first launch fixes that gain. Zero preparations give no gain information. If the area values and step h = 1/3 are both assumed with w = h²/A, zero fitted parameters remain. Those choices set a response per declared step. They supply no conversion of observer ticks to seconds, matter phase normalization or gravitational coupling.

The reconstructed matrix predicts all 11,025 entries of the one-seam impulse bank exactly and has the same digest as the [26-column reconstruction](action.json) that assumed a larger class. These are consistency checks on the same known simulator. The 105 individual probes were left out of the two-pattern solve. The [independent Collider check](collider.py) compares that matrix with the sibling field implementation. A tree of released stocks with fixed exterior supplies no such face calibration on its own.

From RER, omit `--mounted` to use the deposited chart alone.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.weights --mounted
