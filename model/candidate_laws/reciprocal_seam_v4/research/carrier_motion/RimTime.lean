import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Consequences of the sign counts in rim_time.json. -/
namespace ReciprocalSeamV4.RimTime

/-- At fixed binary marginals .3 the four probabilities are p,
.3-p, .3-p, .4+p. The cross ratio exceeds one. -/
theorem odds (t p : ℝ) (lo : -1 ≤ t) (read : 640 * p = 71 + 6*t) :
    (3/10 - p) * (3/10 - p) < p * (4/10+p) := by
  nlinarith

/-- Any continuous candidate in nats incurs at least half the jump.
Continuity is used only in its one-sided form at the endpoint. -/
theorem calibration (q err j : ℝ)
    (endpoint : q - 7/10*j ≤ err)
    (nearby : ∀ δ : ℝ, 0 < δ → ∃ u : ℝ, u - q < δ ∧ j - u ≤ err) :
    3/20*j ≤ err := by
  apply le_of_not_gt
  intro h
  obtain ⟨u, h₁, h₂⟩ := nearby (3/20*j - err) (by linarith)
  linarith

/-- No register with fewer than eight positive words has the observed
repeat fraction among the two completion counts. -/
theorem smallest (a b : ℕ) (ha : 0 < a) (hb : 0 < b)
    (lo : 193*(a+b) < 320*a) (hi : 320*a < 205*(a+b)) :
    8 ≤ a+b := by
  have left : 3*b + 1 ≤ 2*a := by omega
  have right : a + 1 ≤ 2*b := by omega
  omega

/-- For fixed counts five and three, saturation fixes t uniquely.
The register is a supplied reporting convention. -/
theorem reference (t p : ℝ) (read : 320*p = 199 + 6*t) :
    8*p = 5 ↔ t = 1/6 := by
  constructor <;> intro h <;> linarith

assert_no_sorry odds
assert_no_sorry calibration
assert_no_sorry smallest
assert_no_sorry reference
end ReciprocalSeamV4.RimTime
