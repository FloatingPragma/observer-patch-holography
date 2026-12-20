import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# One capacity comparison and two different surveys

a is the signed area change at equal proper volume. v is the signed
volume change at equal proper radius. The relation between these two
readings needs the small-ball comparison with its remainder.
-/

namespace UnisonLatch.Volume

/-- An area bound on the interior entropy and a shared budget have
opposite first variations at a smooth tight point. -/
theorem both_tight {s a η : ℝ} (shared : s + η*a = 0)
    (ordinary : s - η*a = 0) : s = 0 ∧ η*a = 0 := by
  constructor <;> linarith

/-- A full reference suffices for the sign. Both capacities refer to
the same volume. Only the reference must be close to saturation. -/
theorem one_sided {S₀ S₁ A₀ A₁ η C d₀ d₁ : ℝ}
    (full : C - d₀ ≤ S₀ + η*A₀) (fits : S₁ + η*A₁ ≤ C + d₁) :
    S₁-S₀ + η*(A₁-A₀) ≤ d₀+d₁ := by linarith

/-- Direct finite prediction, with additive error in each comparison. -/
theorem deficit {s a v η r e b : ℝ} (hη : 0 < η) (hr : 0 < r)
    (stock : s + η*a ≤ e)
    (survey : 3*v - r*a ≤ 3*b) :
    3*η*v ≤ r*(e-s) + 3*η*b := by
  have h₁ := mul_le_mul_of_nonneg_left stock hr.le
  have h₂ := mul_le_mul_of_nonneg_left survey hη.le
  linarith

theorem shrinks {s a v η r e b : ℝ} (hη : 0 < η) (hr : 0 < r)
    (stock : s + η*a ≤ e)
    (survey : 3*v - r*a ≤ 3*b)
    (detected : r*e + 3*η*b < r*s) : v < 0 := by
  have h := deficit hη hr stock survey
  by_contra! hp
  have h₀ := mul_nonneg (show 0 ≤ 3*η by linarith) hp
  linarith

/-- If the predictor has fixed the volume reading, the two errors
must account for the entire entropy excess. -/
theorem unchanged {s a v η r e b : ℝ} (hη : 0 < η) (hr : 0 < r)
    (stock : s + η*a ≤ e)
    (survey : 3*v - r*a ≤ 3*b)
    (same : v = 0) : r*s ≤ r*e + 3*η*b := by
  have h := deficit hη hr stock survey
  rw [same] at h
  linarith

assert_no_sorry both_tight
assert_no_sorry one_sided
assert_no_sorry deficit
assert_no_sorry shrinks
assert_no_sorry unchanged

end UnisonLatch.Volume
