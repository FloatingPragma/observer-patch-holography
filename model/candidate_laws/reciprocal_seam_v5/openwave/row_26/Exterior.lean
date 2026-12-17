import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr
import Mathlib.Util.AssertNoSorry

/-! Two angularly calibrated radii in one static spherical vacuum.
    k is the common background, c the curvature of the proposed interior.
    F and H are the rim and outer squared radial gradients respectively.
    The observed h is the ratio of squared clock rates. No assumption of
    continuity of the derivative at the rim. -/
namespace V5Common.Exterior

theorem comparison {R s k c F H h μ : ℝ}
    (inner : R * F = R - 2*μ - k*R^3)
    (outer : s * H = s - 2*μ - k*s^3)
    (rim : F = 1-c*R^2) (rate : H = h*F) :
    s * R^3 * (h * F - (1-c*s^2)) = 2*μ * (s^3 - R^3) := by
  have onset : (c-k) * R^3 = 2*μ := by
    rw [rim] at inner
    linarith
  calc
    _ = R^3 * (s * H - s + c*s^3) := by rw [rate]; ring
    _ = ((c-k)*R^3)*s^3 - 2*μ*R^3 := by rw [outer]; ring
    _ = _ := by rw [onset]; ring

theorem absence {R s k c F H h μ : ℝ}
    (pos : 0 < R) (separate : R < s)
    (inner : R * F = R - 2*μ - k*R^3)
    (outer : s * H = s - 2*μ - k*s^3)
    (rim : F = 1-c*R^2) (rate : H = h*F)
    (continuation : h * F = 1-c*s^2) :
    μ = 0 ∧ k = c := by
  have h₁ := comparison inner outer rim rate
  rw [continuation, sub_self, mul_zero] at h₁
  have h₂ : R^3 < s^3 := by gcongr
  have h₃ := (mul_eq_zero.mp h₁.symm).resolve_right (sub_pos.mpr h₂).ne'
  have hm : μ = 0 := by linarith
  refine ⟨hm, ?_⟩
  rw [rim, hm] at inner
  apply mul_right_cancel₀ (pow_ne_zero 3 pos.ne')
  linarith

assert_no_sorry comparison
assert_no_sorry absence
#print axioms absence

end V5Common.Exterior
