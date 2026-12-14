# Does a charge travel like the slower probe?

**The local currents reject an exact massive velocity curve on both electric backgrounds.** With the independently measured upper speed, a pitch giving current .5 should give .63245553 at twice that pitch. The two measured currents there are .63227458 and .63081917. Releasing the speed and mass scales in the comparison cannot resolve the discrepancy. The [corrected volume test](timelike_band.md) uses the actual dispersion instead.

[Probabilities](timelike_probe.json) · [Preparation and inversion](timelike_probe.py) · [Independent checks](test_timelike_probe.py) · [Both zeros free](timelike_offsets.md) · [Ideal slower probe](timelike_volume.md)

## 2a · What is measured in two counts?

Use the [ten-holder release](../row_30/README.md#the-comparison) on 1207–1204–1192–1236–1239–1238–1244–1247–1245–1237. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Keep the matching electric writes in every coherent alternative, the charged inventory with its three exterior colours, the same two orders of visits and the two settings f=−1 and f=0 separate. Each observer counts its own continuing records including waits. One sweep takes two counts.

Use five adjacent pairs as cells. Prepare the lower with equal weight per cell and relative phase −exp(ik). Supply the same normalized internal spinor on each cell. To specify it, take the two columns of the central two-count map for the two internal basis launches and multiply by √5. Divide out the common determinant phase and choose the sign with positive trace. Use the eigenray with negative imaginary part of its eigenvalue. This is a supplied coherent preparation on the positive envelope branch. No intermediate measurement occurs.

Ask 1236, 1239, 1238, 1244 separately for a lower at count one or two on fresh copies. Multiply the probability changes by −5,+5,−5,+5 in order. The two contacts each conserve population and all four signed currents agree. On different copies use only the first internal basis vector at launch and the two [spatial comparisons](../row_30/README.md#the-comparison) at count two. Five times their unconditional probabilities less one give cos k and sin k. All settings have positive cosine.

The [independent calibration](../row_30/waves.json) gives a sharp within-cell transfer p and a zero-pitch half splitting δ. Differentiating cos ω=cos δ−p(1−cos k) gives v=p sin k/sin ω, which predicts all four currents in cells per sweep. This current identity follows by differentiating the between-cell turn as in the [signed current proof](../row_27/cell_current.md#1--why-the-current-is-a-derivative). Choose the lower positive root k₀ for v=.5 before reading the other pitches. Both signs are used at all three settings.

| f | k₀ | v(k₀/2) | v(k₀) | v(2k₀) |
|---|---:|---:|---:|---:|
| −1 | .03537198 | .31626258 | .50000000 | .63227458 |
| 0 | .10621771 | .31654210 | .50000000 | .63081917 |

The separate upper calibration gives speed 1/√2 in these same units on the limiting branch. With that choice v=.5 corresponds to a launch at 1/√2 of the reference speed. An exact relativistic group velocity, with zero pitch origin and that speed, gives 2/√10 at twice the pitch. The [earlier frequency approximation](../row_30/README.md) still holds on its stated band. A small relative error in frequency can accompany a detectable change in its derivative.

## 2b · Can changing the scales fix it?

Assume a common massive branch with velocity c(k−s)/√(C+(k−s)²), where c,C>0 are free. Set the velocity zero by no net transfer. At s=0 the graph of Y=1/v² versus X=1/k² is a line. For each pair of opposite pitches, take the hull of their positive pitch magnitudes and of their direction-corrected currents. Even for unknown s, the unshifted graph has a point in each of these boxes. One argument is shifted left, the other right, and the unshifted function is continuous and increasing. A common phase origin therefore drops out.

At absolute error 10⁻⁸ per hit or fringe probability and exact preparation, the current error is at most 10⁻⁷ and the sine error at most 5×10⁻⁸. Index half, central and double pitch in that order. Propagate each interval through the reciprocal squares. In the ratio below X₁>X₂>X₃, so its extrema occur at corners. The line test requires zero in

    Y₃ − Y₂ + [(X₂−X₃)/(X₁−X₂)] (Y₁−Y₂).

The two intervals lie inside [.00085,.00091] and [.00800,.00804]. A synthetic massive curve with either sign of the pitch shift passes. The [stronger check](timelike_offsets.md) also allows an additive velocity offset. These precision requirements apply to calculated probabilities with the stated apparatus. There is no estimate of available trials from one archived history.

The guide confirms local responses over two counts. Inferring a geodesic would additionally require a freely transported body, a shared space and time calibration, and a test for other forces. The electric medium, a change of momentum convention or a different tracer can give another result. No mass in physical units follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.timelike_probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_timelike_probe" "$m.test_timelike_offsets"
~~~
