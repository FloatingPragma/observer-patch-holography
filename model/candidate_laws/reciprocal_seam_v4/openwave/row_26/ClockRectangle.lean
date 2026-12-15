import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Four endpoint comparisons. The clock formula and the identified response on
the limiting interval are hypotheses. No metric identification is assumed. -/
namespace ReciprocalSeam.ClockRectangle

noncomputable section

abbrev Panel := ℝ → ℝ → ℝ

def cross (y : Panel) : ℝ :=
  y (1/8) (5/8) + y (3/8) (7/8) - y (1/8) (7/8) - y (3/8) (5/8)

def reading (M E P a b : ℝ) : ℝ := ((a+b)*E-P-a*b*M)/(b-a)

theorem correction (y d : Panel) (u v f g : ℝ → ℝ) (c : ℝ) :
    cross (fun a b => y a b + c * d a b + u a + v b +
      (c/2)*(-2*d a b + f a + g b)) = cross y := by
  unfold cross
  ring

theorem compact (M E P : ℝ) :
    -8 * cross (reading M E P) = M/2 - (32/3)*(P-E+M/4) := by
  unfold cross reading
  ring

/-- Unnormalised upper bound avoids any division by a tiny denominator. -/
theorem enclosure (M E P w2 : ℝ)
    (even : E=M/2) (inside : P-E+M/4 ≤ w2*M) (pos : 0 ≤ P-E+M/4) :
    (1-64*w2/3)*E ≤ -8 * cross (reading M E P) ∧
      -8 * cross (reading M E P) ≤ E := by
  rw [compact]
  subst E
  constructor <;> linarith

/-- A common retiming can reproduce all enclosing readings with zero left
displacement and a quadratic displacement on the right. -/
theorem mimics (M E P a b : ℝ) (order : a < b) :
    -(M*b^2-2*E*b+P)/(b-a) + (M*b-E) = reading M E P a b := by
  unfold reading
  have h := sub_ne_zero.mpr order.ne'
  field_simp
  ring

assert_no_sorry correction
assert_no_sorry compact
assert_no_sorry enclosure
assert_no_sorry mimics

end
end ReciprocalSeam.ClockRectangle
