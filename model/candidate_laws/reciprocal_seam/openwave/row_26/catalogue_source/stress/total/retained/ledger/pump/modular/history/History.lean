import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One source, any finite list of commuting linear Gaussian outputs.
The scalar premise is the expectation of the ancillary Gram matrix
in the complex signal column, with the blank outputs whitened. -/
namespace ReciprocalSeam.PumpHistory
set_option autoImplicit false

theorem cap (A B C : ℝ)
    (gram : 0 ≤ A+B - (A^2+C^2) - (B^2+C^2) - 2*(A*B-C^2)) :
    A+B ≤ 1 := by
  by_contra! h
  nlinarith [sq_nonneg (A+B-1)]

/-- The conjugate disturbance cancels the two-read commutator. -/
theorem meter (s t : ℝ) (hs : s*t = 1) :
    1 + s*(-t) = 0 := by
  linarith

/-- The first two waiting readings already generate the mode. -/
theorem recover (P Y : ℝ) :
    (7*(P+Y)-3*((P+7*Y)/3))/6 = P ∧
    (3*((P+7*Y)/3)-(P+Y))/6 = Y := by
  constructor <;> ring

/-- The nominal tip distance times the energy is D. The radius of
the short cut is half its tip distance. B may have either sign. -/
theorem residual (p D B x y e : ℝ)
    (small : |x-(p*D/2-B)| ≤ e)
    (large : |y-(p*D-B/2)| ≤ e) :
    |2*y-x-3*p*D/2| ≤ 3*e := by
  rcases abs_le.mp small with ⟨a,b⟩
  rcases abs_le.mp large with ⟨c,d⟩
  apply abs_le.mpr
  constructor <;> linarith

theorem bounded_history (p D B x y K e : ℝ)
    (hx : 0 ≤ x) (hy : y ≤ K)
    (small : |x-(p*D/2-B)| ≤ e)
    (large : |y-(p*D-B/2)| ≤ e) :
    p*D/2-2*K/3 ≤ e := by
  linarith [(abs_le.mp (residual p D B x y e small large)).1]

theorem free_angle (p D B e : ℝ)
    (small : |D-(p*D/2-B)| ≤ e)
    (large : |2*D-(p*D-B/2)| ≤ e) :
    (p/2-1)*D ≤ e := by
  linarith [(abs_le.mp (residual p D B D (2*D) e small large)).1]

assert_no_sorry cap
assert_no_sorry meter
assert_no_sorry recover
assert_no_sorry residual
assert_no_sorry bounded_history
assert_no_sorry free_angle
end ReciprocalSeam.PumpHistory

namespace ReciprocalSeam.PumpHistory
/-- A single magnitude assigned to the same endpoint interval
fails on one of the two pairs by at least half their separation. -/
theorem projective (a e : ℝ) (hs : |a-22/27| ≤ e) (hl : |a-79/81| ≤ e) :
    13/162 ≤ e := by
  linarith [(abs_le.mp hs).2, (abs_le.mp hl).1]

assert_no_sorry projective
end ReciprocalSeam.PumpHistory
