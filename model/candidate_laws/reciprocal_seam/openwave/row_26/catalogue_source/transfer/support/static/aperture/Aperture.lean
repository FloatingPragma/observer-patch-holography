import Mathlib.Data.Finset.Range
import Mathlib.Data.Finset.Card
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Aperture
set_option autoImplicit false

/-- On the path 0,...,2r the two matchings start at s = 0 and 1.
    Count the pairs whose endpoint at offset d (0 left, 1 right)
    lies among the first k sites. -/
def hits (r k s d : ℕ) : ℕ :=
  ((Finset.range r).filter fun j => 2*j + s + d < k).card

theorem hits_eq (r k s d : ℕ) :
    hits r k s d = min r ((k + 1 - (s+d))/2) := by
  have eq : ((Finset.range r).filter fun j => 2*j + s + d < k) =
      Finset.range (min r ((k + 1 - (s+d))/2)) := by
    ext
    simp only [Finset.mem_filter, Finset.mem_range]
    omega
  unfold hits
  rw [eq, Finset.card_range]

/-- Right endpoint inside means both reports are inside. Left endpoint
    inside means at least one. Count a shared bit with weight z. -/
def budget (r k s : ℕ) (z : ℝ) : ℝ :=
  (1-z) * (hits r k s 1 : ℝ) + z * (hits r k s 0 : ℝ)

theorem prefix_bound (r k : ℕ) {z : ℝ} (hz : 0 ≤ z) (hu : z ≤ 1) :
    budget r k 1 z ≤ budget r k 0 z := by
  have le (d : ℕ) : (hits r k 1 d : ℝ) ≤ (hits r k 0 d : ℝ) := by
    apply Nat.cast_le.mpr
    rw [hits_eq, hits_eq]
    omega
  exact add_le_add (mul_le_mul_of_nonneg_left (le 1) (sub_nonneg.mpr hu))
    (mul_le_mul_of_nonneg_left (le 0) hz)

/-- The half share counts endpoints. On any mask the two matchings
    cover the same internal sites. Only the tips can differ. -/
theorem tips (r : ℕ) (m : ℕ → ℝ) :
    (∑ j ∈ Finset.range r, (m (2*j+1) + m (2*j+2))) -
    (∑ j ∈ Finset.range r, (m (2*j) + m (2*j+1))) =
    m (2*r) - m 0 := by
  induction r with
  | zero => simp
  | succ r ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ, Nat.mul_succ]
    linarith

/-- A blocker can reproduce the same report with no change in work.
    Any fixed estimate of the response on this report incurs a residual
    of at least half the predicted separation on one of the two runs. -/
theorem control (estimate price gain ε : ℝ)
    (h : estimate ≤ ε)
    (g : gain * (price + 1/6) - gain * price - estimate ≤ ε) :
    gain / 12 ≤ ε := by linarith

assert_no_sorry hits_eq
assert_no_sorry prefix_bound
assert_no_sorry tips
assert_no_sorry control
end ReciprocalSeam.Aperture
