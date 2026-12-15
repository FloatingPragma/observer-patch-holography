# One visit separates a collision phase from a change of pressure

**Two senders on opposite sides of 290 can measure the pressure there.** Each sends once on fresh trials. The same comparisons measure a phase of π/2 when two markers meet. Changing the shared question at 291 and 481 changes the pressure at 290 by **11/292**, with no change to that phase. The distinction rules out one proposed way to infer a change in area from the interaction.

[Probabilities](collision_phase.json) · [Detector](collision_phase.py) · [Full guide and controls](test_collision_phase.py) · [Momentum balance](../row_26/pair_pressure.md) · [Area calculation](collision_area.md)

## 2a · What the three observers do

Use 288–291–290–481–483–480 numbered 0 through 5 in this order. Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Use [equal charges with a fixed exterior](../row_26/six_radii.md). A visits 12 and 34, B visits 01,23,45. Prepare each trial immediately before its stated visit, with one continuing local record per participant including waits. The B tests start on fresh copies of the same input, including when the input changes under A. These are calculated follow-ups. They also apply on the [47 prepared groups](../row_28/colour_records.md) by equality of the two full colour operations.

Let i and j be active partners. Choose a third holder k. Pick uniformly one of the [four common bases](../row_26/one_visit.md) and two different letters x,y from it in order.

1. On one series i replaces its letter by x. On a second series it uses y. This discards the old colour of i. The other holders keep their material. Release the **whole** layer.
2. Ask whether i still reports its launch letter. At j and k measure the two colour quadratures X and Y in the x,y plane. Use each axis pair on fresh copies. Each quadrature gives a sign or zero for the unused colour. Score the product, writing zero also for a miss at i. Keep all attempts, including the zero scores.
3. Average over settings. For each launch v form the complex number

       F_v = [XX + YY + i (YX − XY)] / 4.

The main experiment leaves the other contact of k live. A separate control restores that contact with three more isolated turns before readout. Such a reversal is extra apparatus. The pressure comparison below uses only the live numbers and an initial pair frequency. All common axes, preparations, addressed launches and coincidence comparisons are supplied.

## 1 · What the two numbers measure

Let ρ be the input on j,k **after** the simultaneous turn at k, tracing out its partner. That turn commutes with the i,j turn. With restoration or a waiting k, use the original j,k marginal. Define p as the odd probability on ρ. Write the i,j turn as exp(−iθ)(cos θ I + i sin θ Swap). The registered angle is π/4. A hit at i multiplies a matching letter on j by 1 and an unlike letter by a = exp(−iθ) cos θ. Consequently the two experiments read

    F_x = a D,        F_y = conjugate(a) D,
    D = average ⟨yx|ρ|xy⟩ = (1−3p)/12.

Indeed summing |xy⟩⟨yx| over the six ordered unlike pairs in all four bases gives 4 Swap minus the sum over equal answers. The equal sum is I + Swap. This proves the formula on arbitrary three-colour inputs, including coherences with other holders. Neither a common angle inferred from the source contrast nor a stationary input is required.

* The phase of F_y/F_x is 2θ modulo 2π when the ratio exists. The equal-colour blank fixes the phase convention. Replacing the registered exchange everywhere by its conjugate reverses the phase while keeping the one-marker transfer probability. At θ=π/6 the restored comparison gives π/3. With every contact held, it gives zero. A uniform uncorrelated pair has p=1/3 and neither fringe survives. A phase claim on that input would fail.
* For the checked registered turn, p = 1/3 − 4 Re(F_x + F_y), including at the blind input. If the turn is unknown, use 1/3 − 4 Re(F_x + F_y)/(1 + Re(F_y/F_x)) on its stated domain. The control table changes the tested contact on a restored pair. The same phase ratio follows with the other turns changed too wherever the contrast survives.

**Why call this a collision phase?** Restrict to two letters with y marking an occupation. Relative to the blank, the one-marker block has determinant exp(−2iθ). A pair evolving by its antisymmetric product would pick up that determinant on the doubly marked link. The actual two-marker amplitude is 1 there. Their ratio is exactly exp(2iθ). This comparison specifies the independent propagation used for subtraction. It makes no claim of fermionic exchange in space.

On the ordered path define nᵢ as the y indicator. In this binary sector the contact Hamiltonian up to the electric constant is

    θ (nᵢ + nⱼ − hopᵢⱼ) − 2θ nᵢ nⱼ.

Here hop exchanges 10 and 01 and vanishes otherwise. The occupation product commutes with the first term. The test checks every binary input column, including three or more markers, against all minors of the one-marker transfer multiplied by this extra phase per doubly occupied active link. Removing that phase preserves the complete one-marker wave and fails on a double. This last control uses fixed binary axes and changes the colour symmetry. The conjugate and shorter exchanges preserve that symmetry.

## 2a · Energy and pressure from live launches

At A use the four holders 291,290,481,483. Write a,b,c for links 12,23,34. On unprobed copies measure d = 1 − 2 Pr(equal) on a in the common random basis. With P the odd projector, the two launch experiments above give

| Launch i | Receivers j,k | Recovered odd probability on b |
|---|---|---|
| 291 | 290,481 | L = ⟨T_c† P_b T_c⟩ |
| 483 | 481,290 | R = ⟨T_a† P_b T_a⟩ |

For B take a,b,c = 23,12,01 and use 481 and 288 as the senders. The [local energy definition](../row_26/pair_extension.md) and [two face currents](../row_26/pair_pressure.md) give the same inference for either origin,

    q = d + 2R,     q′ = d + 2L,     E = (q+q′)/2 = d + R + L,
    S = L + R − d,                    E − S = 2d.

Here q and q′ are the incoming and outgoing scores. E and S are centred over the visit. Thus these ordinary releases predict the mean [receiver loss slope](../row_26/strain_work.md) in a different apparatus as π S/4. They do not require a displacement between contacts. Each launch discards the sender in a different copy. The inferred numbers concern the original unprobed input. Reading L alone would miss a moving contribution.

On the [three-colour reference](../row_26/joint_regions.md) and [shared pointer trials](../row_19/shared_pointer.md), at A, the answers are

| Input | d | L | R | q | E | S |
|---|---:|---:|---:|---:|---:|---:|
| Reference | 17/73 | 17/73 | 17/73 | 51/73 | 51/73 | 17/73 |
| Sum | 45/146 | 79/292 | 79/292 | 62/73 | 62/73 | 17/73 |
| Difference | 45/146 | 79/292 | 45/146 | 135/146 | 259/292 | 79/292 |

The second launch detects **all** of the 11/146 difference in q, in agreement with the independent whole-guide change. The difference in E is 11/292. The two protocols agree on d. Across all five links the phase remains π/2. On the much smaller stationary outer perturbation with amplitude 1/512 both E and S increase by 1/6144 relative to the reference. At the same amplitude, the inner perturbation gives twice that energy change, with opposite pressure changes at A and B. The receipt includes both origins, the middle and reversed inner changes and every signed rate.

**Precision.** If each signed outcome probability is accurate to ε, each real or imaginary part of F costs at most ε. With the registered phase fixed the uncertainty of each odd reading is at most 8ε. Including ε on the initial equal probability gives at most 18ε on q, E or S and 36ε on a difference. The shared pressure contrast keeps its sign at ε=.001 and the outer one at ε=.000004. Separately, on the tabulated inputs both fringe magnitudes exceed .004. The phase error is at most 2 asin(√2 ε/.004) when √2 ε < .004. These are required accuracies. The detector check propagates complex preparations through all six holders, retains the old sender alternatives separately and projects local signs directly.

**2b · Limit.** These are contact units. The [area test](collision_area.md) asks whether the phase fixes a physical scale. The apparatus has yet to identify a transverse distance, a proper clock or the strength of gravity.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$p.collision_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_collision_phase"
~~~
