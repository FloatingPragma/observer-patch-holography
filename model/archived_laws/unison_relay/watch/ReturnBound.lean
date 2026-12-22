import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Duration of a two-leg return

Match the same departure and reunion window on the home 11 clock
in the waiting and travelling histories. The window has duration 2.
The alternative hand reaches home 16 after a and returns after another b.
Each leg spans at least d in the proposed chart. Its proper duration
must obey the stated segment inequality, e.g. for a causal path in a
flat chart at unit speed of light. A contact or a change of detector
label does not supply that inequality, a physical distance, or a clock
calibration. The measured lower bound on the travelling duration also
requires the hand to measure proper time over these matched windows.
-/

namespace UnisonRelay.Watch.ReturnBound

/-- The two segment bounds combine without assuming equal leg times. -/
theorem combine {a b p r d : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (outward : p^2+d^2 ≤ a^2) (inward : r^2+d^2 ≤ b^2) :
    (p+r)^2 + 4*d^2 ≤ (a+b)^2 := by
  have product := mul_le_mul outward inward
    (add_nonneg (sq_nonneg r) (sq_nonneg d)) (sq_nonneg a)
  have cross : p*r+d^2 ≤ a*b := by
    have square : (p*r+d^2)^2 ≤ (a*b)^2 := by
      linarith [mul_nonneg (sq_nonneg d) (sq_nonneg (p-r))]
    by_contra! h
    have positive := mul_nonneg ha hb
    have gt := mul_self_lt_mul_self positive h
    linarith
  linarith

/-- The maximum possible depth at fixed deficit ε in [0,2]. -/
theorem excursion {a b p r d ε : ℝ} (ha : 0 < a) (hb : 0 < b)
    (window : a+b = 2) (_hp : 0 ≤ p) (_hr : 0 ≤ r)
    (outward : p^2+d^2 ≤ a^2) (inward : r^2+d^2 ≤ b^2)
    (tolerance : 0 ≤ ε ∧ ε ≤ 2) (clock : 2-ε ≤ p+r) :
    d^2 ≤ ε - ε^2/4 := by
  have h := combine ha.le hb.le outward inward
  rw [window] at h
  have low := pow_le_pow_left₀ (sub_nonneg.mpr tolerance.2) clock 2
  linarith

/-- At the limiting squared distance an equal split a=b=1 with both
proper legs 1-ε/2 realizes equality in each segment and the duration. -/
theorem equal_split {d ε : ℝ} (tolerance : 0 ≤ ε ∧ ε ≤ 2)
    (depth : d^2 = ε - ε^2/4) :
    0 ≤ 1-ε/2 ∧ (1-ε/2)^2 + d^2 = 1^2 ∧ (1-ε/2) + (1-ε/2) = 2-ε := by
  rw [depth]
  constructor
  · linarith [tolerance.2]
  · constructor <;> ring

/-- A supplied upper lapse κ relative to the reference clock weakens
the bound. The normalized segment inequalities remain hypotheses. -/
theorem excursion_lapse {a b p r d ε κ : ℝ} (ha : 0 < a) (hb : 0 < b)
    (window : a+b = 2) (hk : 1 ≤ κ)
    (outward : (p/κ)^2+d^2 ≤ a^2) (inward : (r/κ)^2+d^2 ≤ b^2)
    (tolerance : 0 ≤ ε ∧ ε ≤ 2) (clock : 2-ε ≤ p+r) :
    d^2 ≤ 1 - ((2-ε)/κ)^2/4 := by
  have hk0 : 0 ≤ κ := by linarith
  have h := combine ha.le hb.le outward inward
  rw [window, ← add_div] at h
  have low := pow_le_pow_left₀ (div_nonneg (sub_nonneg.mpr tolerance.2) hk0)
    (div_le_div_of_nonneg_right clock hk0) 2
  linarith

assert_no_sorry combine
assert_no_sorry excursion
assert_no_sorry equal_split
assert_no_sorry excursion_lapse

end UnisonRelay.Watch.ReturnBound
