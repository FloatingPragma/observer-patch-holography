# Could changing the volume explain the disagreement?

**One unmeasured volume adjustment can evade the two-region stress test only if it responds to the hidden five-holder change.** A second prediction relates four independently prepared variations. The required ratio of their volume responses lies between 6.7 and 9.5 without choosing either radius.

**Follow-ups.** [Individual history readings](volume_controls.md) fail this condition, including eleven signed pulse delays. The [test with two independently adjustable volumes](two_volumes.md) shows how much history both reconstructions together would need.

[Calculation](volume_direction.py) · [Exact intervals](volume_direction.json) · [Corner checks](test_volume_direction.py) · [Conflict at fixed volume](scale_conflict.md)

## 2a · Directions on the same reference

Use the Level 4 path 291–290–481–483–480 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The inputs are simulated modular readings on supplied preparations. Let M and W denote the inner and whole derivatives at the common reference. Measure repeats at 290 and 483 and delayed colour returns at 481 on separate copies.

* U and H are the [1% directions](nested_stress.md) toward uniform and toward the second harmonic. Y subtracts the negative preparation from the positive preparation in the same receipt. The exact partial traces give M(Y)=0 while W(Y)=.0005221798 nats. Every undisturbed visit cost histogram agrees.
* A and B here label the [local preparations](local_variations.md) with one and two sign tests respectively, each relative to the reference. Use their stationary projections. The finite waits bound the probability error of the specified meters. Identifying optical measurements on those copies with the stationary predictions would require a separate error check.

Use .00001001 and .00007101 nats of absolute error on each M and W, including receipt rounding, the stated calibration and waiting allowance at 10⁻⁶ raw frequency error. Y uses the direct contrast measurement with the same error budget and its proved zero on M.

## 2b · One common matching coordinate

Suppose the two volumes are both held fixed to first order exactly when one differentiable coordinate has zero derivative v. Grant the [leading G2 identification](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L283) only for those variations. Use the same event, material, direction and reference. Require that **all** tangent combinations in this kernel are admitted, with the readings representing the required derivatives on them. The volume-equivalent radius ratio at reference gives k=(ℓ₅/ℓ₃)⁴ ≥ 1 by nesting.

Write D=W−kM. Then D vanishes on the kernel of v, whereas D(Y)>0. Hence v(Y) cannot vanish. Subtract v(i)Y/v(Y) from any direction i to obtain

    v(i)/v(Y) = D(i)/W(Y).

In particular a volume coordinate derived solely from the instantaneous cost histograms, all undisturbed triple marginals together or either consecutive four-holder marginal cannot repair the identification. A general unmeasured coordinate can always be chosen proportional to D algebraically. This gives no evidence that it measures proper volume.

## Predictions to test without a fitted radius

Denote the derivative along i by vᵢ. Take the following signed differences of derivatives, with weights selected from the modular data before any volume reading,

    X = v_H − .15 v_U,       Z = v_A − .645 v_B.

**X and Z must have the sign of v_Y, with X/v_Y > 1 and 6.7 < Z/X < 9.5.** Even the local settings alone require (v_A − .625 v_B)/v_Y > 13.97. Neither the sign nor the absolute size of v_Y is fixed by this argument. For each difference the corresponding D has strictly positive intercept and slope after subtracting the worst errors. A ratio of such lines lies between its value at k=1 and the ratio of its slopes. The exact checks include both endpoints and all error corners.

For a separate held test measure v_B and v_Y. Predict the other three independently using

    vᵢ = cᵢ v_B + dᵢ v_Y,
    cᵢ = M(i)/M(B),     dᵢ = [W(i) − cᵢ W(B)]/W(Y).

The nominal pairs (c,d) for U, H and A are (.034812, −1.2991), (.002242, 1.9880) and (.621476, 17.1539). The receipt gives conservative individual coefficient intervals by corner evaluation. Both denominators stay positive. The test fits no volume parameter on a target.

If the common coordinate is log proper volume of one identified region, use the [chord survey](chord_survey.md). With J its angular average, T its mean unweighted residence and P its lapse-cubed weighted residence, take the derivative of 2 log T − 2 log J + log P. Compare slopes at the same reference, including any motion of the boundary. Finite mixtures need bounds on the slope approximation. With errors εᵢ propagate ε_H+.15 ε_U and ε_A+.645 ε_B before testing X and Z. Avoid division when zero remains possible. The tests include a control changing the A slope only, which fails the held prediction.

No such volume responses are recorded yet. Two independently variable volumes, restricted tangent preparations, unknown apparatus contributions, or finite-size corrections to G2 fall outside the test. In particular the theorem does not require the two geometric controls to reduce to one.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.volume_direction"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_volume_direction"
~~~
