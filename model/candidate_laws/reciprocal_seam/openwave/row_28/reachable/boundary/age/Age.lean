import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of the corner test and the two-sided record. -/
namespace SignalAge

/-- Count the three differences once at each owner. -/
theorem triangle (x y z : ℝ) :
    (x-y)^2+(y-z)^2+(z-x)^2 =
    3*(x^2+y^2+z^2)-(x+y+z)^2 := by ring

theorem all_merged {x : ℝ} (s : x+x+x=0) : x=0 := by linarith

theorem neighbour {x y z : ℝ} (s : x+y+z=0)
    (first : x=0) (second : y=0) : z=0 := by linarith

/-- If the zero-sum condition fails anywhere, the normalized
difference eigenvalue is strictly below one. -/
theorem strict {norm energy remainder m : ℝ}
    (count : 2*energy = 3*norm-remainder) (pos : 0 < remainder)
    (nz : 0 < norm) (rayleigh : 3*norm*m=2*energy) : m<1 := by
  by_contra! h
  linarith only [mul_le_mul_of_nonneg_left h nz.le, count, pos, rayleigh]

/-- A second reflection would give a nontrivial period. -/
theorem unique {r : ℤ → ℝ} {a b : ℤ}
    (left : ∀ n, r (2*a-1-n) = r n)
    (right : ∀ n, r (2*b-1-n) = r n)
    (aperiodic : ∀ p : ℤ, (∀ n, r (n+p) = r n) → p=0) : a=b := by
  have h : 2*(b-a)=0 := by
    apply aperiodic
    intro n
    rw [show n+2*(b-a)=2*b-1-(2*a-1-n) by ring, right, left]
  linarith

/-- The sign of the launch is restored after finding its local origin. -/
theorem fraction {signed total a cross quotient : ℝ}
    (calibration : a ≠ 0) (width : total ≠ 0)
    (measured : a * quotient = -cross)
    (pair : total * cross = -(a*signed)) :
    quotient = signed/total := by
  apply (eq_div_iff width).mpr
  apply mul_left_cancel₀ calibration
  calc
    a * (quotient * total) = total * (a * quotient) := by ring
    _ = a * signed := by rw [measured, mul_neg, pair, neg_neg]

assert_no_sorry triangle
assert_no_sorry all_merged
assert_no_sorry neighbour
assert_no_sorry strict
assert_no_sorry unique
assert_no_sorry fraction
end SignalAge
