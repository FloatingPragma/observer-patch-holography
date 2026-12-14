# Can one face measure the gain across the complete chart?

**For the equal mixed launch at the first contact, yes.** A terminal
quadrature on face 40 or 41 recovers the increase .00241153660 in the
transverse quadratic energy. The displacement energy is unchanged.
Repeat the same contact once more and this local estimate has the wrong
sign. A [calibrated difference between the faces](SPHERE.md#a-local-test-that-works-again-at-the-next-count) recovers the gain on all four comparisons when supplemented with the link reading and the terminal correction from nearby fluxes.

[Preparation](sphere_input.py) · [Full moments](sphere_field.py) ·
[Independent one-contact integration and tests](test_one_face.py) ·
[Experimental joint action](ACTION.md)

## Observer comparison

Use the Level 3 chart of observer 0, release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`.
On fresh copies of 84–87 prepare the lower at either end with equal
probability and the upper at the other. Keep the compensating positives
at 116, 344 and 119. Use the specified gradient mean with c5 fluctuations
and add the +3 electric write on 84→87 when the lower is at 87. Compare
one matched continuing record with and without the exchange. In both
arms the field advances. No intermediate record selects a branch.

At that stop let R be the signed electric sum around a face in the
chart orientation and Φ its raw magnetic flux. Measure **one** supplied
linear quadrature Z = (11/18) Φ + R/6 on each copy. Square the answer
and average over every launch. The instrument must retain the symmetric
cross term. Separately recording the two marginal histograms loses it.

| Face | Mean Z in both arms | Parked ⟨Z²⟩ | Released ⟨Z²⟩ |
|---|---:|---:|---:|
| 40 | −.25 | 18.58225189 | 18.62565954 |
| 41 | +.25 | 18.65131304 | 18.69472070 |

The gain is the difference of the last two columns divided by 18.
Either face suffices. Absolute error .001 per second moment gives
at most .000112 in the inferred gain with the response calibration
fixed. These are calculated expectations and a target resolution.

## Units and reconstruction

Let C be seam by face incidence, A the diagonal of areas and
h=1/3, J=3, κ=18 in the [joint rule](ACTION.md). For nonconstant
orthonormal modes U of A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ² with eigenvalues k, the
solver uses canonical coordinates q and P̄ with bracket unit one.
Return to the raw units of [the field action](AREA.md) by

    R = CᵀE = √κ A¹ᐟ² U k q
    Φ = √κ A¹ᐟ² U (P̄ + h k q/2).

Here k acts diagonally. In particular the second set of canonical
face factors requires both a shear and a scale to give the flux.
For ν²=k(1−h²k/4), H_eff is the sum of (P̄²+ν²q²)/2 with the
vacuum subtracted. It is the transverse part of Q/(2κ) in the
[quadratic comparison](ENERGY.md). The corresponding angular price
χQ per comparison has an additional factor h. The longitudinal
contribution cancels here because both final address probabilities
are unchanged. H_eff increases from .04021094789 to .04262248449,
while its contribution from mean displacement stays .02010547395.
The absolute moments in the table include the full vacuum, including
modes outside the small subspace needed for the exchange.

## Why this particular reading works

Let e select 84→87 and c=Cᵀe. Its two entries are +1 and −1 on
faces 40 and 41, both of unit area. Write E=y+JeP₀ where P₀ selects
the lower at 87. Within the first electric factor let Pₛ be the
evolved projector and D its integral over the unit interval. Both
P₁ and D have normalized two-word trace 1/2 at each incident y.
The parked control uses D=P₁=P₀. Relative to free evolution of y alone,
the [two ordered factors](ENERGY.md#why-the-sign-of-the-change-is-forced)
give

    Φ′ = Φ_free − hJ cD
    E′ = E_free + JeP₁ − h²J C A⁻¹ cD.

On each touched face f, γ=(Cᵀ C A⁻¹ c)ᶠ/cᶠ=7. Therefore
Z=(1−h²γ/2)Φ′ᶠ + hR′ᶠ/2 equals Z_free − hJ cᶠ(D−P₁/2).
In the released-minus-parked difference all terms linear in the
projectors cancel. This holds on both sides of a flux derivative
because their two-word traces are constant. Using P₁²=P₁ leaves

    r = ⟨D² − (DP₁+P₁D)/2⟩
    Δ⟨Z²⟩ = h²J² (cᶠ)² r
    ΔH_eff = h²J² (cᵀ A⁻¹ c) r / (2κ).

For the last identity substitute E′=y+JeP₁+h C A⁻¹Φ′ into
Q=E′²+Φ′ᵀ A⁻¹Φ′−h sym(R′ᵀ A⁻¹Φ′). The shear changes the minus sign
to plus with E replaced by y+JeP₁. Its squared term cancels between
arms and the remaining quadratic terms give the same r.

The incident seam reading x has mean −.598089964609 and variance
7.82563545650. For g=π/4 and w²=g²+(x+1.5)²/36² the two-word trace
gives r as the average of (g/w)² sinc(w)[sinc(w)−cos w]/4.
It is positive even using only ⟨(x+1.5)²⟩<9. The probability of
w>1 is below .019. The [single-link bounds](ENERGY.md#why-the-sign-of-the-change-is-forced)
give at least 25g²/432 below the cutoff and −1/16 everywhere,
so r>.033. Gaussian quadrature gives .04340765880. In contrast
the change of the entire flux covariance is rank one,
−.04731586919 c cᵀ. Flux variance alone falls.

## Repeat the measurement one count later

At count two the field and the active pair retain correlations
from the preceding contact. The normalized trace cancellation used
above no longer applies. Against the same parked history, Δ⟨Z²⟩/18
is −.00154374 at face 40 and −.00151474 at 41. The complete
transverse gain is **+.03287069**. These comparisons include changes
of the means. The [checks](test_one_face.py) compare occupation caps
8 and 12 on the local control and use a separate 64-node integral
on the first visit. Numerical agreement does not bound experimental
or chart errors.

This tests the separate joint extension. Registered v4 keeps the
faces parked during release. The archive supplies the contacts and
stock classes. The background, mixed preparation, aligned counts,
joint step and quadrature analyser are supplied. No spacetime stress,
proper area response or rest energy is inferred.

~~~sh
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.joint_field.test_one_face
~~~
