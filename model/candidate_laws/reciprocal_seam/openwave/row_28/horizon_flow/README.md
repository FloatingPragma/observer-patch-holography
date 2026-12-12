# Can two nested regions determine the boost rate?

**Two modular shifts and one calibrated clock would suffice on the
conformal diamond branch.** The measured Level 4 response instead
has a uniform gap. The larger group distinguishes every nonzero
coherent shift in the smaller group more strongly. The change under
modular evolution falls short of the geometric law by over ten
percent of the outer reading, even allowing every linear combination
of 31 independent electric and flux displacements.

[Design](DESIGN.md) · [Primary records](../boost_overlap/returns.json) ·
[Receipt](receipt.json) · [Integer certificate](measure.py) ·
[Scalar proof](Flow.lean) · [Controls](test_flow.py)

## The finite comparison

Take concentric diamonds with the same midpoint and durations T and
2T on one central observer's proper clock. The smaller group measures
the change A in expectation of its reference modular generator on a
compact displacement. The larger group measures B. Measure the
smaller reading after applying the outer reference modular flow to the
perturbation, averaging the shifts s and −s to get F(s). Thus F(0)=A.
Use blank-subtracted readings and the same source throughout.

Assume the [geometric modular identification](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3855-L3891)
on these diamonds, with the same charge representation and no
source-dependent central term. Require the shifted operations to stay
localized in the inner region for the comparisons used. Then the full
generator (region minus complement) and the regional generator have
the same expectation change because the complement sees the blank.
For curvature inversion also require a round de Sitter region with
central geodesic proper time. Set the speed of light to one.

Use the dimensionless projective coordinate z = tanh(Ht/2) on the
central line, a fractional linear transform of the flat-slicing
conformal time proportional to exp(−Ht). The endpoints of the two
intervals are ±a, ±b with a=tanh(HT/4) and b=tanh(HT/2). Write

    K_b = π(b−z²/b) ∂z,      L_b = π(b+z²/b) ∂z,      D = 2πz ∂z,
    [K_b,L_b] = 2π D,         [K_b,D] = 2π L_b,
    K_a = C K_b − (1/u−u) L_b / 2,   u = a/b,   C = (u+1/u)/2 > 1.

Taking the even part of the adjoint flow removes D. The coefficient
of L_b is multiplied by cosh(2πs). On these charges the result is

    F(s) = C B + (A−C B) cosh(k s),       k = 2π.

A common generator calibration is essential. The same algebra with an
unknown common rapidity rate k predicts, with f=F(s), g=F(2s),

    h = (A−g)/(2(A−f)) − 1 = cosh(k s),
    C = (hA−f)/[(h−1)B],    u = 1/(C+√(C²−1)).

Thus the rate is checked independently of the pulse profile if B>0,
A≠f and h>1. For the stated durations b=2a/(1+a²), so a²=2u−1.
The central clock then gives H = 4 atanh(√(2u−1))/T for 1/2<u<1.
The flat limit has u=1/2. Alternatively, two surveyed waist radii
r,t obey Hr=2a/(1+a²), Ht=2b/(1+b²). Substitution gives

    √(1−H²r²) √(1−H²t²) = 1−C H² r t,
    H² = (2Crt−r²−t²)/[(C²−1)r²t²].

Check the unsquared signs and domain before using that inversion. In
the limit b→1, C=1/(Hr). With SI durations the inferred vacuum
strength is Λ = 3H²/c_light². These are predictions under geometric
hypotheses. An inferred H by itself would still need comparison to the
independent [Level 202 normalization](../fixed_capacity/README.md).

The affine null inclusion gives a related check with C=1. If
K_inner = K_outer − d P and conjugation by the outer modular group
scales P by exp(±2πs), the even formula follows immediately. When
localization is only one-sided, use the second derivative on that
side. In both tests the necessary local equality is

    A″(0) = k² (A − C B).

The [finite inclusion theorem](../../../../../../Lean/QFT/FiniteModularInclusion.lean)
already prevents a strict one-sided invariant inclusion on a finite
linear space. The present check quantifies the discrepancy on the
actual source comparisons without assuming invariance of the whole
space. The [horizon thermality theorem](../../../../../../Lean/Thermodynamics/HorizonThermalitySurface.lean#L13-L57)
declares its boost split. A modular parameter has no supplied
conversion to the proper clock in this test.

## What the observers measure

Reuse the [signed circuit census](../../experiments/loop_caps/README.md#reconstruct-the-modular-generator)
of the complete Level 4 sphere with all offers enabled, seed
2026120113, release `20261203-electric-seams-v1`. Observer 0 and
the [rim owners](../boost_overlap/readings.json) compare opposite
electric signs after calibrated windings. The two groups include
respectively 16 and 31 faces around face 0. The first 31 labels in
the certificate give the outer roster, the first 16 the inner one.
The run index SHA-256 is
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
The archive and covariance hashes are in the receipt. The 51 launches
through 1,900 steps determine the potential-difference and flux
covariance blocks X,P to 10⁻²¹ per entry under the declared step and
Gaussian ground. They are calculated means. No laboratory or shot
resolution at this scale is assumed.

At the pole the reconstructed initial readings are 7.93018547 and
11.33354489 nats, within the prior certified intervals. The modular
derivatives follow from those same covariance blocks. They do not
require sampling a new evolution or fitting a time step.

For any coherent displacement with 16 potential shifts on the inner
faces, zero exterior potential shift in that gauge, and 16 inner
flux shifts summing to zero with no exterior flux shift, the integer
test gives, excluding the zero displacement,

    A < 0.9 B,       36(0.9 B − A) + A″(0) > 0.

[Lean](Flow.lean) checks that these imply A−A″(0)/k² < 0.9 B for
every k≥6, including 2π. Thus neither C=1 nor C>1 is possible on
these records. The sign of B−A alone would have passed. This
excludes the proposed identification for these groups, preparation
family and reference. A different algebra, a controlled limiting
construction or the actual Level 202 observer needs its own evidence.

## How the certificate works

Use dimensionless action units and the potential-centred canonical
coordinates of the circuit census. Write J for differences against
the first face, Z=P⁻¹ and

    R(t) = Jᵀ [J(X−t² Z/4)Jᵀ]⁻¹ J,
    G = ∫₀¹ R(t)dt,      L = ∫₀¹ t² R(t)dt,      H = Z + Z L Z/4.

A coherent displacement q,p changes the modular expectation by
(qᵀGq+pᵀHp)/2. To verify the momentum block, choose W with zero-sum
columns whitening X and diagonalizing Z/4 to λ. In those coordinates
the conditional momentum precision is 4λ. Each oscillator multiplies
that classical precision by g(λ)=atanh(√λ)/√λ. The conditional
coordinates of p are (4λ)⁻¹ Wᵀ Zp by Gaussian regression on total
flux. The central classical cost and conditional classical cost
together have precision Z. Thus the additional precision is
Z W diag((g−1)/(4λ)) Wᵀ Z, giving H. The centre of the smaller group
can shift after outer evolution and its classical cost must be kept.

On the outer leaf of fixed total flux, q′=H_B p modulo constants and
p′=−G_B q. Embed the inner matrices by zeros on outer-only faces.
For pure q the second derivative of the inner reading is

    qᵀ (G_B H_A G_B − G_A H_B G_B) q.

For pure p interchange G and H. The two results add for a joint
shift because the energy blocks separate and the generator swaps
them. The [checker](measure.py) tests the symmetric parts.

The existing [resolvent certificate](../../experiments/loop_caps/charge.py)
bounds every exact integrand by its proposed diagonal form times
1/(1±e). The same bound holds with the nonnegative weight t².
In the diagonal basis the scalar integrals are g and (g−1)/λ.
The checker widens their rational intervals for rounding, then uses
the resulting operator norm errors in both matrix blocks. A product
of matrices with nominal norm bounds Nᵢ and errors eᵢ has error at
most ∏(Nᵢ+eᵢ)−∏Nᵢ. Symmetry lets the maximum absolute row sum
bound each nominal operator norm. Subtract the resulting error times
the identity **before** restricting the fluxes to zero total. Positive
leading minors by fraction-free elimination certify both strict
inequalities in each sector. The second-error entries in the receipt
bound the matrices of twice the second derivative.

[Tests](test_flow.py) independently diagonalize the conditional
covariance, reject a false gap for identical groups and recover
radius five from a constructed pair of clocked diamonds.

## Replay from the RER root

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_flow
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_flow
python3 -B -m "$m.measure" | diff - "$d/receipt.json"
python3 -B -m unittest "$m.test_flow"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Flow.lean")
```
