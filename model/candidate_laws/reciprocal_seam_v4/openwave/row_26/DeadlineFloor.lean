import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A rare yes event cannot retain a strictly negative rate of change under
a uniform first-order approximation. This concerns raw probabilities with all
attempts counted. The optical calibration and the uniformity over deadlines
are separate hypotheses. -/

namespace ReciprocalSeam.DeadlineFloor

variable {ι : Type*} {P : ι → ℝ → ℝ} {d : ι → ℝ}

/-- A common right neighbourhood for every detector setting at fixed tolerance. -/
def UniformRight (P : ι → ℝ → ℝ) (d : ι → ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∀ t : ℝ, 0 < t → t < δ →
    ∀ i, |P i t - P i 0 - t * d i| ≤ t * ε

/-- One positive strength suffices. Only an upper bound on the remainder
is needed, and an absolute measurement allowance can be included in E. -/
theorem finiteFloor {p y slope t κ E : ℝ} (hy : 0 ≤ y) (ht : 0 < t)
    (drop : slope ≤ -κ) (error : y - p - t * slope ≤ E) :
    t * κ - E ≤ p := by
  linarith [mul_le_mul_of_nonneg_left drop ht.le]

/-- Given a required drop κ, take t = δ/2 at tolerance κ/2. Below the
resulting blank floor, every slope exceeds −κ. -/
theorem rareEvent (pos : ∀ i t, 0 < t → 0 ≤ P i t) (uniform : UniformRight P d)
    {κ : ℝ} (hk : 0 < κ) :
    ∃ floor : ℝ, 0 < floor ∧ ∀ i, P i 0 < floor → -κ < d i := by
  obtain ⟨δ, hδ, bound⟩ := uniform (κ / 2) (half_pos hk)
  have ht := half_pos hδ
  refine ⟨δ / 2 * (κ / 2), mul_pos ht (half_pos hk), ?_⟩
  intro i low
  by_contra! drop
  have upper := (abs_le.mp (bound (δ / 2) ht (half_lt_self hδ) i)).2
  have lower := finiteFloor (pos i _ ht) ht drop upper
  linarith

/-- A family of settings with arbitrarily small blank probabilities and
a common nonzero loss refutes uniformity, even if no blank is exactly zero. -/
theorem obstruction (pos : ∀ i t, 0 < t → 0 ≤ P i t) {κ : ℝ} (hk : 0 < κ)
    (rare : ∀ a : ℝ, 0 < a → ∃ i, P i 0 < a ∧ d i ≤ -κ) :
    ¬ UniformRight P d := by
  intro uniform
  obtain ⟨a, ha, bound⟩ := rareEvent pos uniform hk
  obtain ⟨i, low, drop⟩ := rare a ha
  exact (bound i low).not_ge drop

/-- In particular a zero blank permits only a nonnegative right response.
For a single setting this needs only a pointwise derivative. -/
theorem zeroBlank (pos : ∀ i t, 0 < t → 0 ≤ P i t) (uniform : UniformRight P d)
    {i : ι} (zero : P i 0 = 0) : 0 ≤ d i := by
  by_contra! neg
  obtain ⟨a, ha, bound⟩ := rareEvent pos uniform (neg_pos.mpr neg)
  have h := bound i (zero.trans_lt ha)
  linarith

/-- Pointwise control does not suffice. A clipped response has slope −1
at every positive blank p, with zero residual on its own interval (0,p). -/
theorem clipped {p t : ℝ} (ht : t < p) :
    max (p - t) 0 - p - t * (-1) = 0 := by
  rw [max_eq_left (sub_nonneg.mpr ht.le)]
  linarith

assert_no_sorry finiteFloor
assert_no_sorry rareEvent
assert_no_sorry obstruction
assert_no_sorry zeroBlank
assert_no_sorry clipped

end ReciprocalSeam.DeadlineFloor
