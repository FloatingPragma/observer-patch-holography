# How much of the gravity prediction can one boundary support?

**A single boundary suffices for a conditional prediction of attraction, clock shift and bend.** The area argument needs only a nearly saturated reference and a bound on the comparison. The five-holder measurement gives a numerical tolerance for those assumptions. A separate test rejects using the early transmissions as that area meter.

**Follow-up.** [Every later transmission after sender replacement](boundary_signals.md) still leaves an ambiguity. The resulting [minimum unused capacity](reserve.md) exceeds the allowance for the stated mass floor if the matched trials represent the same proper volume and that reader determines the area.

[Replay](outer_ceiling.py) · [Readings](outer_ceiling.json) · [Independent signal and entropy checks](test_outer_ceiling.py) · [Nested experiment](nested_contraction.md)

## 2a · What reaches the opposite observer?

Use the [Level 4 contacts](shared_relays.md) 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the four registered exchanges live. On fresh trials 291 replaces its colour by a chosen ray or a uniform blank just before its first inward contact. At a chosen age 480 checks the same ray. Reverse the roles for the other direction, again aligning to the first inward contact. Keep every outcome. The contrast C is 3/2 times the difference of match frequencies. This extends the [two-link test](live_prompt.md) to four links.

Compare the reference to the weak 1% change and the [minus preparation](history_control.md). The latter has the same undisturbed regional readings as the reference. From [481's delayed colour comparisons](single_history.md) on separate copies recover the finite full entropy using the [nested experiment](nested_contraction.md). Allow .000001 absolute error per frequency for this discrimination, with the same exact calibration assumptions.

| Input | C at 4 and 5 | C at 6 and 7 | C at 8 | Lower bound on entropy gain, nats |
|---|---:|---:|---:|---:|
| Reference | .007342920 | .312630638 | .511895874 | baseline |
| Weak | .007810356 | .313298652 | .511807198 | .00519234 |
| Minus | .007322670 | .312670637 | .511791524 | .00004635 |
| Matched early signal | .007342920 | .312630638 | .511844032 | .00122021 |

Both directions agree at each displayed age. The first three contrasts vanish by the order of contacts. The receiver waits after each even arrival, so the odd count repeats its reading. The two positive entropy changes with opposite shifts at four exclude either monotone orientation for that indicator where both area losses are required.

For the last row choose a mixture of the uniform comparison, the second harmonic and the minus preparation. Solve the three linear equations matching normalization and the reference contrasts at four and six. The solution is interior with weights about (.001076800, .004111251, .994811949). The weights were selected to match those readings. Separate propagation of both arms in another basis checks them to 10⁻⁹ with the stored rounded weights. The count-eight prediction differs by .000051842, above the .000006 combined frequency allowance. No gravitational interpretation of count eight was used.

For a stable area reader using only these early frequencies, the reference and matched trial are indistinguishable at the stated resolution. At matched proper volume and total additional slack below .00122021 nats, their full-register entropies require distinct areas. This excludes a common assignment from those data alone on the stated family. Different apertures or extra clock or angular measurements remain possible.

## 2b · The shorter theorem route

Take the **weak** change in the [nested comparison](nested_contraction.md) with its less demanding .00001 frequency tolerance. Its outer gain is at least .00459071 nats. Suppose the full calibrated bulk register is this register, the proper volumes match and η is fixed independently. Let the reference fall short of the common entropy ceiling by at most d₀ and allow the weak comparison to exceed it by d₁. The [finite gap theorem](../../../reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/capacity/Ceiling.lean#L10-L26) and [paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1001-L1014) give

    η(A_ref − A_weak) ≥ .00459071 − d₀ − d₁ − other identification errors.

This uses the general scalar inequality only. All records here are v4. With additional errors and slack together below .00000071, take d = .00459 as a strict lower bound. With the tighter .000001 frequency tolerance in the table the same d tolerates total additional slack below .00060234. For other allowances use the remaining positive difference. No second saturation or nested radius inversion is needed for this step.

Apply the [static spherical mass argument](ceiling_mass.md) with that d. It requires the same regular, increasing areal-radius survey and rest balance in both preparations, complete nonnegative density, Λ = 0 and G = 1/(4η). The reference can be curved. For weak areal radius R, proper energy E and active mass M this gives, in natural units,

    ER > .00036526,
    MR > .00143919 if dr/dℓ ≥ .99 throughout the sourced interior.

With nonnegative density and strictly increasing regular radius the first inequality alone gives M > 0. It gives no comparison of the two total masses. Add a smooth static vacuum exterior with both directional balances, no surface layer, geodesic releases, common proper clocks and transparent geodesic light. Set h = 2GM/R with 0 < h < 1/2 for a simple nonturning case. For stations at R and 2R the [exterior calculation](../row_27/exterior.md) then predicts

    inward initial areal acceleration j(r) = GM/r²,
    j(R) = 4j(2R) > 0,
    received / emitted clock interval = √((1−h/2)/(1−h)) > 1,
    bend ≥ 2(√(15/16) − √(3/4)) h > 0 for launch sine 1/2.

These are common predictions on one hypothetical calibrated source. The v4 entropy gain is calculated. The physical region, small reference reserve, stress, calibration of η and propagation premises remain to be established. [Separating mirror latency](../row_27/optical_control.md) is a field control on a separate chart. No measured G, acceleration, light bend or time dilation is inferred here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.outer_ceiling"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_outer_ceiling"
~~~
