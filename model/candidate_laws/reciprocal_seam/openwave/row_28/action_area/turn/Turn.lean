import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace TransferTurn

/-- The outside endpoints drop out. -/
theorem corner {a b x y c e f g : ℝ}
    (first : e = a + x) (second : f = b + y)
    (through : g = a + b + x + y - 2*c) (read : g = e + f) : c = 0 := by
  linarith

/-- The sum field is orthogonal to both constant differences.
The diagonal entries agree once the measured cross terms vanish. -/
theorem equal_norms {a b c x y z : ℝ}
    (first : (a + x + y) - (x + b + z) = 0)
    (second : (x + b + z) - (y + z + c) = 0)
    (xy : x = 0) (xz : y = 0) (yz : z = 0) : a = b ∧ b = c := by
  constructor <;> linarith

/-- The Gram matrix of the two through fields has determinant 1/4. -/
theorem norm {q r : ℝ} (hq : 0 < q) (hr : 0 < r) (root : r^2 = 3)
    (det : 4*((2*q)*(2*q)-q^2) = 1) : 2*r*q = 1 := by
  have pos : 0 < 2*r*q := mul_pos (mul_pos (by norm_num) hr) hq
  have h : (2*r*q)^2 = 1 := by
    calc
      _ = 4*r^2*q^2 := by ring
      _ = 1 := by rw [root]; linarith
  nlinarith

/-- Use two calibrated endpoints on the shared leg and opposite fluxes. -/
theorem scale {q r u H : ℝ} (hr : 0 < r) (root : r^2 = 3)
    (unit : 2*r*q = 1) (shared : 2*q*u = 1/54)
    (magnetic : 1 ≤ 12*u*H) : 54*u = r ∧ 3*r ≤ 2*H := by
  have h : 54*u = r := by
    calc
      _ = 54*(2*r*q)*u := by rw [unit]; ring
      _ = 54*r*(2*q*u) := by ring
      _ = r := by rw [shared]; ring
  refine ⟨h, ?_⟩
  have e : r*u = 1/18 := by
    nlinarith only [congrArg (fun a : ℝ => r*a) h, root]
  have g := mul_le_mul_of_nonneg_left magnetic hr.le
  linarith only [g, congrArg (fun a : ℝ => a*H) e]

/-- Three necessary inequalities after averaging over the two loops. -/
theorem incompatible {a b : ℝ} (positive : 0 < a)
    (upper : a < 1) (hbpos : 0 < b)
    (atHub : 4*a+1 ≤ 9*a^2)
    (atNear : 1+b+(1-a) ≤ 9*(1-a)*b)
    (atFar : 3 ≤ 7*(1-b)) : False := by
  have hb : b ≤ 4/7 := by linarith
  have he : 0 < 8-9*a := by
    by_contra! neg
    nlinarith [mul_nonpos_of_nonpos_of_nonneg neg hbpos.le]
  have ha : a ≤ 18/29 := by
    nlinarith [mul_le_mul_of_nonneg_left hb he.le]
  nlinarith [mul_le_mul_of_nonneg_left ha positive.le]

assert_no_sorry corner
assert_no_sorry equal_norms
assert_no_sorry norm
assert_no_sorry scale
assert_no_sorry incompatible
end TransferTurn
