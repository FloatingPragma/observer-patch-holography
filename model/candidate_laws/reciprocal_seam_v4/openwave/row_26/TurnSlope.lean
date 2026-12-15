import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional comparison of grazing slopes at fixed radius. The optical
slope law and the dispersion calibrations are inputs. No field equation
or identification of a measured clock with a lapse is assumed here.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TurnSlope.lean -/

namespace ReciprocalSeam.TurnSlope
open scoped Topology

variable {r α β f L D : ℝ}

theorem slope (hr : 0 < r) (hf : 0 < f) (law : L = -f + α*D/(r*f)) :
    α*D = r*f*(L+f) := by
  have e : α*D/(r*f) = L+f := by rw [law]; ring
  exact ((div_eq_iff (mul_pos hr hf).ne').mp e).trans (mul_comm _ _)

theorem completed (ha : 0 < α) (law : α*D = r*f*(L+f)) :
    D + r*L^2/(4*α) = r*(f+L/2)^2/α := by
  have hD : D = r*f*(L+f)/α := (eq_div_iff ha.ne').mpr (by rw [mul_comm D, law])
  rw [hD]
  ring

theorem blank (hr : 0 < r) (hf : 0 < f) (law : α*D = r*f*(L+f)) :
    L = -2*f ↔ α*D = -r*f^2 := by
  constructor
  · intro h
    rw [law, h]
    ring
  · intro h
    apply mul_left_cancel₀ (mul_pos hr hf).ne'
    linear_combination h - law

theorem contrast {f₀ f₁ L₀ L₁ D₀ D₁ : ℝ} (ha : 0 < α)
    (zero : α*D₀ = r*f₀*(L₀+f₀)) (trial : α*D₁ = r*f₁*(L₁+f₁))
    (tuned : L₀ = -2*f₀) :
    D₁-D₀ = r*(L₀^2-L₁^2)/(4*α) + r*(f₁+L₁/2)^2/α := by
  have base := completed ha zero
  rw [tuned] at base ⊢
  linear_combination completed ha trial - base

/-- At the tuned blank, the response of f drops out even if the ruler
varies. The same radius and dispersion factor must be used throughout. -/
theorem first_variation {F A S : ℝ → ℝ} {df dL dD : ℝ} (ha : 0 < α)
    (law : ∀ᶠ t in 𝓝 (0:ℝ), α*A t = r*F t*(S t+F t))
    (tuned : S 0 = -2*F 0)
    (hf : HasDerivAt F df 0) (hs : HasDerivAt S dL 0) (hd : HasDerivAt A dD 0) :
    dD = r*F 0/α*dL := by
  have h : HasDerivAt (fun t => α*A t)
      (r*df*((S+F) 0) + r*F 0*(dL+df)) 0 :=
    ((hf.const_mul r).mul (hs.add hf)).congr_of_eventuallyEq law
  have e := (hd.const_mul α).unique h
  rw [Pi.add_apply, tuned] at e
  rw [div_mul_eq_mul_div]
  apply (eq_div_iff ha.ne').mpr
  linear_combination e

/-- Two calibrated dispersions determine both unknowns at a single
radius without tuning to a blank. -/
theorem two_slopes {M : ℝ} (hr : 0 < r) (hf : 0 < f) (apart : β ≠ α)
    (first : α*D = r*f*(L+f)) (second : β*D = r*f*(M+f)) :
    f = (α*M-β*L)/(β-α) ∧ D = r*f*(M-L)/(β-α) := by
  constructor
  · apply (eq_div_iff (sub_ne_zero.mpr apart)).mpr
    apply mul_left_cancel₀ (mul_pos hr hf).ne'
    linear_combination α*second - β*first
  · apply (eq_div_iff (sub_ne_zero.mpr apart)).mpr
    linear_combination second - first

assert_no_sorry slope
assert_no_sorry completed
assert_no_sorry blank
assert_no_sorry contrast
assert_no_sorry first_variation
assert_no_sorry two_slopes

end ReciprocalSeam.TurnSlope
