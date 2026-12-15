# Two distance comparisons on the same records as the conserved action

**Three homes recover a two-mode reading. A separate set of homes and a two-copy exchange test reproduce all 21 comparisons.** Keeping the overall response adds an independent measurement relevant to the material action. The distances by themselves lose it.

[Readings](response_ranges.json) · [Calculation](response_ranges.py) · [Controls](test_response_ranges.py) · [Two-copy experiment](neutral_collision.md) · [Source and geometry](action_frame.md) · [Clock test](../row_27/conformal_echo.md)

## What was transferred from the spacetime paper?

The current carrier-motion work compares two private answers of a mark. The common filter gives a distance in a half space. The collision gives a distance invariant under changes of the receiver. [A separate replay](../row_27/paired_ranges.md) tests the numerical relation on the original moving releases. Here the two answers are two *relative placements* in a different preparation. We calculate what those distance formulas predict, then check them without the original colour apparatus.

## 2a · Which observers could do this?

Take the six registered homes of [group 4077605815](member_duration.md), Level 202 radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In catalogue order call them 0…5, distinct from the centre of the slice. On fresh copies at f=0 and −1 keep three lower charges and the same exterior. Replace one of the upper stocks by a vacancy. In the order 0,2,3 use the three localized launches and one equal superposition of the first two with relative phase +i as pilots. All three slots have charge zero. Hold their relative phases unrecorded until the terminal comparison.

Run two free sweeps, four continuing writes per holder, including waits. At that stop 0,2,3 report their joint lower bits on every trial. Separately 1,4,5 use their own three bits. Each team subtracts its intact frequencies. The [three-home calibration](face_meter.md) distinguishes all four coordinates on each team for this group. Each predicts a quantity on the other side. For example, at f=0 the first team predicts the lower frequency at 4 as .3651667143 on the central preparation and .3698186962 on the diluted one. These agree with direct propagation within 10⁻¹⁰. These are calculated probabilities. They need a calibrated field, shared launch convention and matched clocks.

Let s be the uniform unit vector in the three slots. It propagates like intact U on this instrument. Take the two columns of Q to be (1,−1,0)/√2 and (1,1,−2)/√6. For a launch with frequency matrix ρ the identifiable part is K=Q†ρQ. The pilot responses convert readings to the four traces of K against I,X,Y,Z. Coherences with s remain invisible to these charge records. With exact pilots, the largest coefficient sum is below 449 across both fields and both teams. Thus 10⁻⁵ absolute error on each subtracted frequency costs below .00449 per coordinate. Nonlinear distance errors require a lower determinant and reference frequency bound.

## 2b · Which comparisons agree?

Put g=K₂₂, z=K₁₂/g, h=√det K/g. Use only positive definite inputs. Write K=(m I+v·σ)/2, with v unnormalized. The filter and collision formulas give

    Dᵢⱼ = |zᵢ−zⱼ|²+(hᵢ−hⱼ)²
    cosh dᵢⱼ = (mᵢmⱼ−vᵢ·vⱼ)/(4√(det Kᵢ det Kⱼ))
    Dᵢⱼ = 2 hᵢ hⱼ (cosh dᵢⱼ−1).

D is squared Euclidean separation with one reference choice. The last equality follows by expanding two determinants. Swapping the reference can change D. A common invertible two-mode filter multiplies both determinants by the same factor and leaves d fixed. The [independent preparation comparison](neutral_collision.md) needs the two neutral copies, booked permutations and disjoint sign readings. It reproduces both results at ten decimals for all 21 pairs of seven preparations. It uses no later charge histogram.

* **Same normalized comparisons, different action.** Compare the equal mixture I/3 with half that mixture plus half the coherent uniform placement. K halves while both distances to every pilot remain fixed. The conserved response changes from .2216666845 to .1108333422 radians per matched count at f=0. A change of transmission can also scale K. Distinguishing the two operations requires a fixed gain.
* **Different comparisons, same action.** The [two opposed phase preparations](action_frame.md) have d=ln 4 and D=1.44. All five conserved contact readings agree in both fields. At f=0, home 4 instead reports .3560400766 and .3649893882.
* **One source variation.** In the [regional test](member_regions.md) take the central mixture plus or minus diag(2,−1,−1)/12. Each is at d=artanh(1/4) from the centre. Signed direction and transmission matter.

The two teams have reconstructed distances **between preparations**. They have yet to show that these are lengths between stationary signal events or that any determinant measures proper spatial volume. A [four-timestamp prediction](../row_27/conformal_echo.md) tests the extra clock assumption.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.response_ranges"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_response_ranges" "$m.test_neutral_collision"
~~~
