import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Geometric phase of a stock-driven oscillator from local optical returns. -/
set_option autoImplicit false
namespace ReturnClock

/-- Write c = cos δ, where δ is the free oscillation angle between tours
plus π when the direction alternates. y n is the weighted sine of nδ.
A sum of successive return differences fixes the entire unwrapped phase. -/
theorem split {c : ℝ} {y p : ℕ → ℝ}
    (start : p 0 = 0) (first : p 1 = 0) (zero : y 0 = 0)
    (optical : ∀ n, y (n+2) = 2*c*y (n+1) - y n)
    (phase : ∀ n, p (n+2) = 2*p (n+1) - p n + y (n+1)) (n : ℕ) :
    2*(1-c)*p n = n*y 1 - y n := by
  have paired (k : ℕ) :
      2*(1-c)*p k = k*y 1 - y k ∧
      2*(1-c)*p (k+1) = ((k:ℝ)+1)*y 1 - y (k+1) := by
    induction k with
    | zero => simp [zero,start,first]
    | succ k ih =>
      rcases ih with ⟨h,l⟩
      constructor
      · rw [Nat.cast_succ]
        exact l
      · rw [Nat.cast_succ, phase k, optical k]
        linarith only [h,l]
  exact (paired n).1

/-- Multiply each slope by the charge factor and mode weight. -/
theorem forward {x w : ℝ} (hx : x ≠ 0) (hw : w ≠ 0) :
    (x/w)*(w/3)/(2*(1-(1-x/18))) = 3 := by
  rw [show 1-(1-x/18)=x/18 by ring]
  field_simp
  ring

theorem reversed {x w : ℝ} (hx : 36-x ≠ 0) (hw : w ≠ 0) :
    (x/w)*(-w/3)/(2*(1+(1-x/18))) = -3*x/(36-x) := by
  rw [show 1+(1-x/18)=(36-x)/18 by ring]
  field_simp
  ring

theorem slower {x w : ℝ} (hx : 18-x ≠ 0) (hw : w ≠ 0) :
    (x/w)*(-2*(w/3)*(1-x/18))/(2*(1+(2*(1-x/18)^2-1))) =
      -3*x/(18-x) := by
  rw [show 1+(2*(1-x/18)^2-1)=2*((18-x)/18)^2 by ring,
      show 1-x/18=(18-x)/18 by ring]
  field_simp
  ring

assert_no_sorry split
assert_no_sorry forward
assert_no_sorry reversed
assert_no_sorry slower
end ReturnClock
