import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two independently available first variations at a common reference.
A, V and Z denote changes of area, proper volume and unresolved entropy.
The logical entropy change is assumed to be −Z. The geometric formulas,
the availability of the combined tangents and stationarity are inputs. -/

namespace ReciprocalSeam.RimShift

/-- Stationarity on the kernel of the total volume differential. -/
def Balanced (η A V Z a v z : ℝ) : Prop :=
  ∀ x y : ℝ, x * V + y * v = 0 → η * (x * A + y * a) = x * Z + y * z

variable {η A V Z a v z R q π dR I : ℝ}

/-- Two source controls alone force an area change when the entropy and
volume responses are not proportional. No division by a response is needed. -/
theorem compensate (balance : Balanced η A V Z a v z)
    (contrast : v * Z ≠ V * z) :
    v * V - V * v = 0 ∧ η * (v * A - V * a) = v * Z - V * z ∧
      v * A - V * a ≠ 0 := by
  have eq := balance v (-V) (by ring)
  simp only [neg_mul, ← sub_eq_add_neg] at eq
  refine ⟨by ring, eq, ?_⟩
  intro h
  rw [h, mul_zero] at eq
  exact contrast (sub_eq_zero.mp eq.symm)

/-- Move the rim to cancel V. A separately measured entropy drift z
on the rim control must be subtracted as well. -/
theorem calibrated (balance : Balanced η A V Z a v z) (hv : 0 < v)
    (rim : a = (2 * q / R) * v) :
    η * (A - 2 * q * V / R) = Z - V * z / v := by
  have eq := balance 1 (-(V / v)) (by
    rw [one_mul, neg_mul, div_mul_cancel₀ _ hv.ne', add_neg_cancel])
  rw [rim, one_mul, one_mul, neg_mul, neg_mul, ← sub_eq_add_neg,
    ← sub_eq_add_neg, mul_left_comm (V / v), div_mul_cancel₀ _ hv.ne'] at eq
  rwa [div_mul_eq_mul_div, div_mul_eq_mul_div] at eq

/-- A spectator rim preserves the register to first order. -/
theorem spectator (balance : Balanced η A V Z a v 0) (hv : 0 < v)
    (rim : a = (2 * q / R) * v) :
    η * (A - 2 * q * V / R) = Z := by
  simpa using calibrated balance hv rim

/-- For a regular spherical ball take I to be the integral of
r m(r) / h(r)^(3/2) from the centre to R. The raw source motion dR
of the rim can be arbitrary. π denotes the geometric constant. -/
theorem moment (balance : Balanced η A V Z (8 * π * R) (4 * π * R^2 / q) 0)
    (hp : 0 < π) (hr : 0 < R) (hq : 0 < q)
    (area : A = 8 * π * R * dR)
    (volume : V = 4 * π * R^2 / q * dR + 4 * π * I) :
    -(8 * π * η * q / R) * I = Z := by
  have rim : 8 * π * R = (2 * q / R) * (4 * π * R^2 / q) := by
    field_simp
    ring
  rw [← spectator balance (by positivity) rim, area, volume]
  field_simp
  ring

/-- Positive unresolved slope corresponds to a negative weighted moment. -/
theorem moment_sign (hp : 0 < π) (hr : 0 < R) (hq : 0 < q) (he : 0 < η)
    (eq : -(8 * π * η * q / R) * I = Z) : 0 < Z ↔ I < 0 := by
  have h : 0 < 8 * π * η * q / R := by positivity
  rw [← eq, neg_mul, neg_pos]
  simpa using (mul_lt_mul_iff_right₀ h (b := I) (c := 0))

assert_no_sorry compensate
assert_no_sorry calibrated
assert_no_sorry spectator
assert_no_sorry moment
assert_no_sorry moment_sign

end ReciprocalSeam.RimShift
