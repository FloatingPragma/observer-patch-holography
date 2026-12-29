import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One mass and one cosmological term on a static round vacuum annulus.
Each x is r³, each measured y is r² times the inward areal acceleration at
release in units c=1. Assume independent length and time calibration. -/
namespace OPH.HeldShells

noncomputable def prediction (mass lambda x : ℝ) := mass - lambda*x/3

theorem third_shell (mass lambda x₁ x₃ weight : ℝ) :
    prediction mass lambda ((1-weight)*x₁ + weight*x₃) =
      (1-weight)*prediction mass lambda x₁ + weight*prediction mass lambda x₃ := by
  unfold prediction
  ring

/-- The middle reading must lie inside this envelope for any mass and Λ. -/
theorem held_error (mass lambda x₁ x₃ weight y₁ y₂ y₃ e₁ e₂ e₃ : ℝ)
    (hl : 0 ≤ weight) (hu : weight ≤ 1)
    (h₁ : |y₁ - prediction mass lambda x₁| ≤ e₁)
    (h₂ : |y₂ - prediction mass lambda ((1-weight)*x₁+weight*x₃)| ≤ e₂)
    (h₃ : |y₃ - prediction mass lambda x₃| ≤ e₃) :
    |y₂-((1-weight)*y₁+weight*y₃)| ≤ e₂+(1-weight)*e₁+weight*e₃ := by
  rw [third_shell] at h₂
  have ha := abs_le.mp h₁
  have hb := abs_le.mp h₂
  have hc := abs_le.mp h₃
  have hp : 0 ≤ 1-weight := by linarith
  have a := mul_le_mul_of_nonneg_left ha.1 hp
  have b := mul_le_mul_of_nonneg_left ha.2 hp
  have c := mul_le_mul_of_nonneg_left hc.1 hl
  have d := mul_le_mul_of_nonneg_left hc.2 hl
  apply abs_le.mpr
  constructor <;> linarith only [a, b, c, d, hb.1, hb.2]

/-- This bounds an inferred Λ using absolute release readings. Testing a
model prediction still requires a value obtained independently of the fall. -/
theorem inferred_lambda (mass lambda x₁ x₃ y₁ y₃ e₁ e₃ : ℝ)
    (hx : x₁ < x₃)
    (h₁ : |y₁ - prediction mass lambda x₁| ≤ e₁)
    (h₃ : |y₃ - prediction mass lambda x₃| ≤ e₃) :
    |3*(y₁-y₃)/(x₃-x₁)-lambda| ≤ 3*(e₁+e₃)/(x₃-x₁) := by
  have hd := sub_pos.mpr hx
  have h := abs_le.mp h₁
  have k := abs_le.mp h₃
  unfold prediction at h k
  have eq : 3*(y₁-y₃)/(x₃-x₁)-lambda =
      (3*(y₁-y₃)-lambda*(x₃-x₁))/(x₃-x₁) := by
    field_simp [hd.ne']
  rw [eq, abs_div, abs_of_pos hd]
  apply div_le_div_of_nonneg_right _ hd.le
  apply abs_le.mpr
  constructor <;> linarith only [h.1, h.2, k.1, k.2]

assert_no_sorry third_shell
assert_no_sorry held_error
assert_no_sorry inferred_lambda

end OPH.HeldShells
