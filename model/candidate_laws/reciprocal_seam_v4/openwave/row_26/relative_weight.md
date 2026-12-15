# Relative active mass from one ball

An observer compares two static preparations, each against its own blank, in
the same rest frame and the same ball of reference radius R. A single radius
can bound the ratio if observers independently localize **all** nonnegative
excess in arm i inside r ≤ aᵢR with 0 ≤ aᵢ < 1. The localization and the
ball's proper ruler must agree. The [colour comparisons](dual_meter.md)
alone do not supply that ruler.

Use the [weak static, flat reference calculation](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3239-L3247).
Take Y to be the first-order proper area loss at fixed proper volume,
with common gain κ = 4πG in natural units. A regional entropy increase
can serve as Y with κ = π if the normalized ball kernel and the
fixed-volume entropy balance with area coefficient 1/(4G) hold on the
same material variations. An optical loss has a different lapse term.

    Yᵢ(R) = κR (Mᵢ − Iᵢ/R²),    Mᵢ = ∫ dmᵢ,    Iᵢ = ∫ r² dmᵢ.

With the stated support, 0 ≤ Iᵢ ≤ aᵢ²R² Mᵢ. Let [Lᵢ,Uᵢ] enclose Yᵢ,
including calibration and approximation errors, with L₁ ≥ 0 and L₂ > 0.
Eliminating the common conversion gives the sharp interval

    (L₁/U₂)(1 − a₂²) ≤ M₁/M₂ ≤ (U₁/L₂)/(1 − a₁²).

Point weights at the centre and the two outer limits attain the endpoints
in the finite kernel. Equal normalized second moments give the signal ratio
directly. [The exact controls](relative_weight.json) give [8/9, 4/3] for
equal unit signals with a₁ = 1/2 and a₂ = 1/3. A signed excess of −2 at
the centre and +4 at half radius gives the same unit signal and mass 2.

## Removing the profile

Repeat at 2R on the same preparations. For either arm fully inside R,
2Y(2R) − Y(R) = 3κRM even for signed weights. Divide the two contrasts
to identify the ratio when the denominator is resolved. For finite errors
use 2L(2R) − U(R) and 2U(2R) − L(R) to bracket each contrast.
[Two nested surveys](annular_mass.md) treat the nonlinear static geometry.

Hold out 4R and 16R. The [finite moment theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RegionalMoments.lean#L102)
requires 4Y(R) − 17Y(4R) + 4Y(16R) = 0 under compact support. An extra
unit at 3R leaves both initial signals unchanged and gives residual 32
in the controls. Anything beyond 16R escapes even this check.

The [exterior relative mass identity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SphericalDust.lean#L319)
also cancels a common gain, using calibrated source counts instead.
[Source accounting](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean#L11)
and [the blank comparison](weigh.md) are still needed to isolate one
excitation's rest energy from supports, binding, motion and field changes.
These are [algebraic controls](relative_weight.py) with [exact tests](test_relative_weight.py).
No catalogue excitation has been weighed here.
