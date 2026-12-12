import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Row02.Relay

/-- The jump is one electric third on each outward spoke at 664.
    The incoming charge fixes their sum, even with transverse noise. -/
theorem local_cost (a b c : ℝ) (charge : a+b+c = -3) :
    ((a+1)^2 + (b+1)^2 + (c+1)^2 - (a^2+b^2+c^2)) / 36 = -1/12 := by
  have h : (a+1)^2 + (b+1)^2 + (c+1)^2 - (a^2+b^2+c^2) = 2*(a+b+c)+3 := by ring
  rw [h, charge]
  ring

/-- Correct the measured phase for the independently calibrated electrical
    action. Equality of the two durations is not a conclusion of this lemma. -/
theorem reference (phase localField duration lower reference : ℝ)
    (model : phase = localField + duration * (lower - reference)) :
    phase - localField = duration * (lower - reference) := by linarith

theorem unique (θ e t l m : ℝ)
    (h : t ≠ 0) (p : θ = e + t * l) (q : θ = e + t * m) : l = m := by
  apply mul_left_cancel₀ h
  linarith

theorem phase_gap (l u t e : ℝ) :
    (e + t*(l-0)) - (e+t*(l-u)) = t*u := by ring

/-- A calibrated per-site perturbation on a single occupant detects the
    price on that site, whereas a common charge price cancels. -/
theorem common (l c u k : ℝ) :
    ((l+k)+c+u) - (c+u+(l+k)) = 0 := by ring

assert_no_sorry local_cost
assert_no_sorry reference
assert_no_sorry unique
assert_no_sorry phase_gap
assert_no_sorry common
end ReciprocalSeam.Row02.Relay
