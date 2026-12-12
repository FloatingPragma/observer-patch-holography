# Two clocks that reject the electric shift

Between the [same two received marks](../README.md), the electric phases change appreciably when four neutral singles on the pole rim are replaced by a neutral charged group. Two combinations of local clocks give **equal elapsed electric action** at all three receivers, both with and without this change. The more precise comparison bounds the difference between faces 9 and 4 to 0.54 parts per million under the simulation's count model. The two combinations both recover a deliberately imposed 200 ppm clock shift.

This answers a narrower question than gravitational redshift. The clocks compare the action of the stationary c4 electric factor over a shared signal interval. They supply no independent identification of this action with the proper time of other instruments. A proper clock shift and extra light delay from a weighed source remain open.

[Simulation](measure.py) · [Binary counts](readings.json) · [Independent fields](fields.py) · [Checks](test_transfer.py) · [Finite identities](Transfer.lean)

## What the stations compare

Use the complete Level 4 sphere, all contacts enrolled, from release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. These are commissioned simulations on the registered wiring.

Replay the two opposite circulations from face 429 at the interval set by the [sender's first full turn](../README.md). Keep that send program when changing the stationary source. Fresh copies omitting the second mark separate its arrival from the continuing first wave. At each site use the same two received marks and the same [bearing measurement](../README.md#who-counts-which-events). A stationary minimum electric field has zero curl. The c2 field update is linear and the stocks are held between split and readout. Hence the marked field minus its blank has the same evolution on both source preparations, including the same initial split on both copies. The replay checks the marks against the earlier counts.

At each face use two independent transitions on neighbouring oriented edges. In thirds of the electric charge unit the incoming charge at the first end is $s$. The two other stationary balancing stocks are at owners 3583 and 3582. All preparations have total charge zero and keep one load per owner.

| Hand | Active edge charges before the split | $s$ | Balancing charges | Spectator |
|---|---|---:|---|---:|
| Weak | −3, 0 | 3 | +1, +1 | +1 |
| Colour | 0, +1 | 1 | +1, −3 | +1 |

Each hand uses seven fresh placements of its spectator. Start every copy with the minimum electric field of its charges and the same c5 radiation. Split once with a signed seam write, leave the matter at rest while radiation evolves, then recombine and read the two binary quadratures. One initial order and one launch polarity suffice. The seven placements are separate experiments. The signed sum is calculated on recorded phases.

## Why seven placements work

Let $D$ be the oriented incidence taking edge fields to outgoing charge, $L=DD^T$ the owner graph Laplacian and $e=(u,v)$ the exchange edge. Write $p,u,v,r$ for consecutive rim owners. Set a local test potential $\phi$ to 3 at $p$, 1 at $u$, −1 at $r$, and zero everywhere else. Compute the weights $w=L\phi$ from neighbours alone. In particular $w_u=w_v=0$. The seven nonzero weights on each tested patch are $8,1,1,-1,-3,-3,-3$. For example, on 2→14 the placements in order of native address are 0, 1, 3, 12, 13, 15 and 257 with weights −3, −3, 8, 1, 1, −3 and −1. Only these weights enter the clock. No voltage is applied.

Let $E_j$ be the starting field at spectator placement $j$. The corresponding charge is $\rho+\mathbf1_j$ for a fixed $\rho$. The sum of weights is zero, so $\sum w_j E_j$ has divergence $w$. As a sum of minimum fields it is a gradient. The gradient with this divergence is unique, since a divergence-free gradient has zero squared norm by summation by parts. Consequently

$$
 \sum_j w_j E_j=D^T\phi,\qquad
 \sum_j w_j E_j(e)=\phi_u-\phi_v=1.
$$

This remains true if distant wiring or static charges change and the stated local weights remain valid. The same identity holds on the exchanged arm with its minimum field $E'_j$. The registered seam swap also creates a transverse displacement. It is the same for every placement since the signed current is the same. The activated edge and the changing spectator never coincide.

Use the positive order and polarity of the [parent fringe calculation](../README.md#one-neutral-assembly-two-comparisons). The signed left-minus-right gap $r$ enters that fringe with phase $-nr$. At local record $n$ this gives

$$
 \psi_j(n)=\gamma_j+T(n)+\frac{s n}{108}\left[E_j(e)+E'_j(e)\right].
$$

The origins $\gamma_j$ may differ. The transient and common optical drive $T(n)$ may vary with time. A fixed extra c4 linear term also contributes a common increment because its pairing with the exchange displacement is independent of the spectator. These statements use the specified seam-local quantization. An arbitrary new phase separately assigned to every charge sector could change them.

Take the argument of the product of unit fringes raised to the signed weights. Between the two received signals the origins and the common terms cancel. The unwrapped change obeys

$$
 \Delta\Psi=\sum_j w_j\Delta\psi_j=\frac{s}{54}\,\Delta n.
$$

The hand therefore reads $54\Delta\Psi/s$ in c4 reference intervals. This factor uses the declared $h=1/3$ and $\kappa=18$. Both constants cancel in a ratio of identical hands. The counter decoder sees no electric fields, record numbers, source identity or signal timing. It does require ordered intermediate readings for phase unwrapping. On matched copies use local spacings at most 32 records. The largest phase increment is then $32/18<\pi$ even with ample margin for the controls. The sender interval was 685, recovered in all twelve ordinary comparisons.

## A static source and a control with the same charges

At four consecutive owners **256, 512, 768, 1024** on pentagonal face 0 replace upper singles by a weak lower and three different colours, respectively. These charges are $(-3,+1,+1,+1)$. This changes the longitudinal fields. The primary calculation uses the difference of the squared norms of both minimum fields. An independent [check](fields.py) routes electric flow $(-3,-2,-1)$ along the three consecutive rim edges and subtracts the projection onto the span of the face circulations. The result has squared norm 5.288443819758. Its reading $\Delta E$ on the active edge predicts the change $-s\Delta E/54$ in the signed left-minus-right static gap per record.

| Face | Edge | Added electric reading | Raw gap change |
|---|---|---:|---:|
| 4 | 2→14 | −0.080175989 | +0.004454222 |
| 4 | 14→15 | −0.075084213 | +0.001390448 |
| 14 | 9→11 | −0.041323852 | +0.002295770 |
| 14 | 11→10 | −0.032933357 | +0.000609877 |
| 9 | 10→57 | −0.017869143 | +0.000992730 |
| 9 | 57→62 | −0.021259843 | +0.000393701 |

For a different placement put −3 at 512 and +1 on its three neighbours 256, 515, 768. The minimum field is exactly the gradient of minus the indicator at 512. It has squared norm 3 and zero reading on every tested edge. The same calculation at owner 0 and neighbours 1024, 3, 256 has zero exterior field, but some spectator placements on face 4 overlap that source. The control at 512 avoids all the clocks. The control checks the fields independently of the counter experiment.

## What a common rate change would do

An additional station factor multiplying the stationary action over the interval would multiply both hand readings after cancellation. An electrical offset by itself does not. Here are the observed outer-to-inner ratios minus one, in parts per million, for face 9 relative to face 4.

| Preparation | Weak | Colour |
|---|---:|---:|
| Without the quartet | −0.540 to +0.522 | −1.458 to +1.604 |
| Rim quartet | −0.531 to +0.531 | −1.605 to +1.457 |
| Quartet and planted +200 ppm at 9 | +199.465 to +200.527 | +198.420 to +201.482 |

The last row changes only the stationary phase factor in the detector simulation. It demonstrates sensitivity to a shared multiplicative change. The field propagation and common transient stay fixed. No such factor is inferred from the law. The comparison cannot separate a time rescaling from an inverse local change of action unit. A timing change common to all placements and additive in the individual phases cancels. A mobile material medium, altered charge-sector law or nonstationary exchanges would require another test.

Each of 4,508 binary means uses $2^{50}$ ideal independent trials sampled by a binomial draw. A Hoeffding union bound for $2^{16}$ means at 99% simultaneous coverage gives complex error radius $2\sqrt{\log(2^{17}/0.01)/2^{50}}+2\cdot10^{-10}$ including probability rounding. Divide by measured contrast and take the arcsine, sum errors with absolute weights and add the two endpoint errors. The bounds exclude physical calibration, laboratory preparation and floating-point uncertainties.

## Replay

[Lean](Transfer.lean) proves gradient uniqueness and cancellation of a common phase and baseline in the weighted action. The operator, placement and timing arguments above are separate. From RER with the mounted archive and adjacent Collider checkout run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
M=model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.proper_frequency.transfer
P=model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/proper_frequency/transfer
python -B -m "$M.measure" --verify
python -B -m "$M.fields"
python -B -m pytest -p no:cacheprovider -q "$P"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$P/Transfer.lean")
~~~
