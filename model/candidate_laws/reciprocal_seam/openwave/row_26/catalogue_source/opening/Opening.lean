import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Endpoint balances for a strict transfer. The chart calculation is separate. -/
namespace ReciprocalSeam.CatalogueSource.Opening
set_option autoImplicit false

theorem balance (v r : ℝ) :
    ((v + 3)^2 - v^2) / 36 =
    (6*v + 9*r) / 36 + (1-r) / 4 := by ring

theorem voltage (v : ℝ) :
    ((v + 3)^2 - v^2) / 36 = 0 ↔ v = -(3/2) := by
  constructor
  · intro e
    nlinarith
  · rintro rfl
    norm_num

theorem prices (v r : ℝ) (level : 204 * v = -(116 + 90 + 100))
    (dipole : 204 * r = 145) :
    ((v + 3)^2 - v^2) / 36 = 0 ∧
    1/4 + (6*v + 9*r) / 36 = 145/816 ∧
    (1-r) / 4 = 1/48 + 7/136 := by
  rw [voltage]
  constructor
  · linarith
  constructor <;> linarith

theorem decrease (v plus minus : ℝ)
    (polar : plus - minus = 12*v)
    (upper : plus ≤ 35/6)
    (gap : 35/6 + 18 < minus) :
    ((v+3)^2 - v^2)/36 < 0 := by
  nlinarith

assert_no_sorry balance
assert_no_sorry voltage
assert_no_sorry prices
assert_no_sorry decrease
end ReciprocalSeam.CatalogueSource.Opening
