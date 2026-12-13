import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two disjoint intervals with the same turns as the record geometry
reduce the time projectivity to a scaling. -/
namespace ReciprocalSeam.Twice
set_option autoImplicit false

/-- The sign governing the ratio M(u)/M(v) versus u/v. -/
theorem compare {a b c d u v U V : ℝ}
    (hu : U*(c*u+d)=a*u+b) (hv : V*(c*v+d)=a*v+b) :
    (U*v-u*V)*(c*u+d)=(v-u)*(b+c*(u*V)) := by
  linarith [congrArg (v * ·) hu, congrArg (u * ·) hv]

/-- In each band the product of two positive increasing functions
of the ratios matches the measured one. Thus the two linear values
straddle zero. Values H and L stand for u*M(v). -/
theorem scale {b c H₁ H₂ L₁ L₂ : ℝ}
    (apart : L₁ < H₂) (apart' : L₂ < H₁)
    (high : 0 ≤ b+c*H₁) (high' : b+c*H₂ ≤ 0)
    (low : 0 ≤ b+c*L₁) (low' : b+c*L₂ ≤ 0) :
    b = 0 ∧ c = 0 := by
  have zero : c = 0 := by
    rcases lt_trichotomy c 0 with neg | eq | pos
    · linarith [mul_lt_mul_of_neg_left apart' neg]
    · exact eq
    · linarith [mul_lt_mul_of_pos_left apart pos]
  subst c
  exact ⟨by linarith, rfl⟩

assert_no_sorry compare
assert_no_sorry scale
end ReciprocalSeam.Twice
