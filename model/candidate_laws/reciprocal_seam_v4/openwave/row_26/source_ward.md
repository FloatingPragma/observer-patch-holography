# Can a change of contact cost mimic energy flowing into a region?

**Two launch comparisons isolate this ambiguity.** At observer 481 the next colour repeat changes from ¾ to ⅝ although all the material currents on the preceding visit agree. On the measured sign channels, a regional energy reading which changes only through those currents must ignore this difference. With an independent trace calibration this gives a route to the shell prediction without a moving-frame measurement.

[Measured probabilities](source_ward.json) · [Replay](source_ward.py) · [Exact checks](test_source_ward.py) · [Shell preparations and prediction](shell_signs.md)

## 2a · Same currents, different next contact

Use the [Level 4 release](contact_clock.md) on 291–290–481–483–480, numbered from 0. The receipt pins the archive, run manifest and earlier trials. Keep ordinary colours, fixed exterior and both alternating visits. A contacts 01 and 23, B contacts 12 and 34. Each holder counts continuing records including waits. Supply fresh copies, the common colour chart and the indicated phases. Let |j⟩ mean colour 2 at j with colour 1 elsewhere.

* At A prepare (|0⟩ ± |3⟩)/√2.
* At B use the reflected preparations (|4⟩ ± |1⟩)/√2. To present them at B prepare the inverse A image at release and run the ordinary A.

Compare the [five scores q from first replies](first_replies.md) with the signs in the [eight-slot table](contact_tensor.md) before and after one visit. Use separate trials for the [colour repeats](live_source.md). Keep all misses. At B the table is reflected and q is returned to physical holder order.

For either A launch all five scores start at 1/2. They become (1/2,1/2,1/2,3/4,1/4). The only energy flow is 1/4 from 480 toward 483. The pressure currents also agree. At B reflect these observations. The phases cannot be distinguished within any initial triple. The [continuity equations](stress_balance.md) then force equal next scores as well.

But the **next inner active odd probability** v is zero on plus and 1/2 on minus. After A the two amplitudes at 290 and 481 have equal magnitudes 1/2 and relative sign ±. Their odd probability is half the squared difference. The corresponding repeat at 481 is (3−v)/4. The measurement distinguishes the phases even allowing .01 absolute error per repeat. The registration of v uses the upcoming active link at 481 at either origin.

## 1 · The conserved response to a local change of duration

For each region consider a first-order reading Z at the start of a visit. For example Z could be the response to an infinitesimal localized time change, in common action units. Allow **any linear combination of the eight sign means** with arbitrary coefficients at each of A and B, reused whenever that origin recurs. Compare differences, so offsets cancel. There are six distinct means. Equivalently,

    Z_h = w_h · q + b_h v,       h = A,B.

Indeed the two end scores give the end sign means. Knowing v then fixes both active signs. Subtract the active sign from each interior q and divide by two to get the remaining three. This restriction to specified channels is a premise.

For a conserved regional reading impose the following discrete Ward identity. The change Z′−Z on a visit equals some fixed weighted sum of the measured energy currents J on the two idle links. The two weights for A and the two for B are free. No positivity, radial interpolation or values of the weights are assumed.

**Only Z = w · q survives, with one w at both origins.** There are 16 coefficients including the currents. The [test](test_source_ward.py) finds rank 11 over the rationals using exact dyadic turns. It suffices to ask the identity on five sharp addresses at A, the first four at B, and (|0⟩+|j⟩)/√2 at A for j=1,2. These are eleven independent equations. Conversely any w with current coefficients wᵢ₊₁−wᵢ works on every input by continuity. These five solutions exhaust the possibilities. Thus in this class eleven exact calibration equations suffice for arbitrary colour correlations. The weights themselves need not be fixed.

The **two phase comparisons alone** suffice for the sign inference below. Let Δₕ subtract the reading on the minus launch from that on the plus launch starting at h. Then Δₕ Z=0, Δₕ Z′=−b_next/2. Equal currents therefore force both b's to vanish, even if equal current records alone determine the change by a nonlinear rule. The conclusion about a common w uses the stronger linear identity.

## 2b · The sign test at one surveyed cell

Assume the physical density response is the midpoint Y=(Z+Z′)/2 in that same cell. Use the [shell comparisons](shell_signs.md) t, L, R relative to their stated references, taking differences at a common calibration. Write ℓ=(0,1,1,0,0) and r for its reflection. In A then B order the two *opening* records (q,v) for each comparison are

| Comparison | A | B |
|---|---|---|
| t, either visit | ((ℓ+r)/3,1/3) | ((ℓ+r)/3,1/3) |
| L, starting at A | (ℓ,0) | (ℓ,1/2) |
| R, starting at B | (r,1/2) | (r,0) |

These follow from the equal before and after scores on the specified visits. Z may use different coefficients on A and B. For every such choice,

    3 Y(t) = Y_A(L) + Y_B(R) − Δ_A Y − Δ_B Y.

Here Δₕ Y = −b_next/4. If the first two responses are nonnegative and the two phase differences vanish, the target density is nonnegative. Bounds ε₁,ε₂ on the absolute phase differences allow a negative contribution of at most (ε₁+ε₂)/3, plus any errors on the two controls divided by three. These are tolerances on the surveyed reading, distinct from those on colour repeats.

**Independent strain test.** Let the physical longitudinal trace ρ−p respond only to the active contact derivatives at the same visit, with arbitrary fixed linear coefficients. This is the [equal time and length perturbation](metric_contact.md), whose exchange response measures active odd rates. At A the target changes the outer and inner rates by (0,1/3) and R changes them by (0,1/2). At B use L. A nonnegative trace on the indicated control gives a nonnegative target trace at each visit. No conversion of flux to a boost is needed.

Use equal sweep weights. Grant the same proper-region correspondence for density and pressure as in [the sign test](shell_signs.md). For **both ρ and ρ−p** the three target moments are (4,28,68). Their combination with weights (5,−8,3) vanishes. Its kernel is positive on 1 < x < 3 and zero elsewhere, so both nonnegative responses vanish there almost everywhere. Hence p=0 and m=16 on the annulus under the same regularity assumptions. This gives the same conditional acceleration, clock and bend predictions.

## Why an independent measurement matters

Try Z at A equal to (q₃+q₄)/2−3v/4 and reflect it at B. This is the [positive operator](mixed_shell.md) at the waiting end, nonnegative on every input against blank. Both control midpoints are 1/16 but the target response relative to the correlated reference is −1/12. On each phase pair the midpoint changes from 13/32 to 7/32. Thus this proposed reading fails the current check. This scalar control alone does not reproduce the full shell survey.

The experiment verifies the material side and the finite implications. Regional responses made by weighting q satisfy the identity by construction. To use it for gravity, an independently calibrated response to local changes in proper time and length must obey the same tests, including the midpoint and channel restrictions, with no omitted source or transport. The law has not yet identified this physical survey or its strength. See [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.source_ward"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_source_ward"
~~~
