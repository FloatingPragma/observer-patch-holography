import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace PersistentSignal

/-- Numerator of the invariant in one visible mode with eigenvalue k. -/
def score (k u v : ℝ) : ℝ := 9 * (u-v)^2 + k*u*v

theorem step {k u v w : ℝ} (update : 9*w = (18-k)*v - 9*u) :
    score k v w = score k u v := by
  unfold score
  linear_combination (w-u)*update

theorem window (k : ℝ) (s : ℕ → ℝ) (y : ℝ)
    (release : s 0 = y) (rest : s 1 = y)
    (rule : ∀ n, 9*s (n+2) = (18-k)*s (n+1) - 9*s n) (n : ℕ) :
    score k (s n) (s (n+1)) = k*y^2 := by
  induction n with
  | zero => rw [release, show 0+1 = 1 from rfl, rest]; unfold score; ring
  | succ n => exact (step (rule n)).trans ‹score k (s n) (s (n+1)) = k*y^2›

/-- The signed cross term survives unrelated readout delays on two releases. -/
theorem paired {plus minus own remote cell patch weight cross : ℝ}
    (p : plus = own + remote + 2*cross)
    (m : minus = own + remote - 2*cross)
    (dual : weight*cross = -(cell*patch)) :
    weight*(minus-plus) = 4*cell*patch := by
  linear_combination weight*m - weight*p - 4*dual

/-- A finite sample block with maximum magnitude peak must clear this floor.
    CS is Cauchy-Schwarz on the visible subspace in the inverse metric. -/
theorem visible {peak norm own remote cross : ℝ}
    (own_pos : 0 < own) (cs : cross^2 ≤ own*remote)
    (bound : remote ≤ norm*peak^2) :
    cross^2 ≤ own*(norm*peak^2) :=
  cs.trans (mul_le_mul_of_nonneg_left bound own_pos.le)

assert_no_sorry step
assert_no_sorry window
assert_no_sorry paired
assert_no_sorry visible
end PersistentSignal
