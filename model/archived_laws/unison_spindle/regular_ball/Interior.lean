import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra for a regular filling. The geometric first variations,
integral identities and observer calibration are hypotheses. -/
namespace Spindle.Interior

/-- The improved stress includes the surface term. -/
theorem improved (kinetic gradient trace beta : ℝ) :
    (kinetic + gradient)/2 + beta*trace/3 =
    (kinetic + gradient + beta*trace)/2 - beta*trace/6 := by ring

/-- A harmonic extension minimizes the spatial gradient integral. -/
theorem required (kinetic gradient trace beta degree rest : ℝ)
    (hk : 0 ≤ kinetic) (hr : 0 ≤ rest)
    (extension : gradient = degree*trace + rest) :
    (degree/2+beta/3)*trace ≤ (kinetic+gradient)/2 + beta*trace/3 := by
  linarith

/-- A cut with zero first variation of the integrated squared
mean curvature cannot enclose a positive measured lower bound. -/
theorem incompatible (source low scalar flux surface : ℝ)
    (bound : low ≤ source) (pos : 0 < low)
    (constraint : scalar = 2*source) (regular : flux = scalar)
    (variation : surface = -2*flux) (fixed : surface = 0) : False := by
  linarith

/-- Integrating the scalar constraint with the quadratic ball weight. -/
theorem excess (V A radius weighted curvature : ℝ)
    (constraint : curvature = 2*weighted)
    (parts : curvature = 8*V-4*radius*A) :
    V-radius*A/2 = weighted/4 := by linarith

/-- Integral of the improved energy of a normalized regular mode. -/
theorem coefficient (gradient W S q Q U : ℝ)
    (parts : gradient = q^2*W + S - 3) :
    (W*U^2/2 + gradient*Q^2/6 + q^2*W*Q^2/3)/4 =
      (W*U^2+(q^2*W+S/3-1)*Q^2)/8 := by
  rw [parts]
  ring

/-- The original angular probe sees no added trace. The mixed
term vanishes under a second independent orthogonality condition. -/
theorem hidden (early late a mixed norm trace : ℝ)
    (blind : trace = 0) (orthogonal : mixed = 0) (scale : norm = 1)
    (enough : late-early < a^2) :
    a*trace = 0 ∧ late < early + 2*a*mixed + a^2*norm := by
  rw [blind, orthogonal, scale]
  exact ⟨mul_zero _, by linarith⟩

/-- Lower and upper uncertainty envelopes may share errors. -/
theorem change (low high early late : ℝ)
    (first : early ≤ high) (last : low ≤ late) (gap : high < low) :
    0 < late-early := by linarith

assert_no_sorry improved
assert_no_sorry required
assert_no_sorry incompatible
assert_no_sorry excess
assert_no_sorry coefficient
assert_no_sorry hidden
assert_no_sorry change
#print axioms incompatible
#print axioms excess
#print axioms hidden

end Spindle.Interior
