import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# A return to observer 13 through 5

These are implications for a proposed optical chart. The experiment must
justify the causal legs and the clock budget. Patch support, the radius
calibration and the speed bounds are separate geometric inputs.
-/

namespace UnisonRelay.Echo

/-- Lower bounds on two displacements consume a single elapsed budget B.
The two effective speed caps may differ, and include any conversion between
the chart clock and the origin clock. A wait at the turn can only cost time. -/
theorem budget {d e t u n m N B : ℝ}
    (ht : 0 ≤ t) (hu : 0 ≤ u) (hN : 0 ≤ N)
    (outward : d ≤ n * t) (inward : e ≤ m * u)
    (hn : n ≤ N) (hm : m ≤ N) (elapsed : t + u ≤ B) :
    d + e ≤ N * B := by
  calc
    d + e ≤ N * t + N * u :=
      add_le_add (outward.trans (mul_le_mul_of_nonneg_right hn ht))
        (inward.trans (mul_le_mul_of_nonneg_right hm hu))
    _ = N * (t + u) := (mul_add N t u).symm
    _ ≤ N * B := mul_le_mul_of_nonneg_left elapsed hN

/-- The four projections on the unit direction v6 are taken at departure
from 13, arrival at 5, departure from 5 and return to 13. Either station
may use different points within its patch at the two ends of its wait. -/
theorem patch_peak {R a b c d t u N : ℝ}
    (ha : R / Real.sqrt 5 ≤ a) (hb : b ≤ -(R / Real.sqrt 5))
    (hc : c ≤ -(R / Real.sqrt 5)) (hd : R / Real.sqrt 5 ≤ d)
    (ht : 0 ≤ t) (hu : 0 ≤ u) (hN : 0 ≤ N)
    (outward : a - b ≤ N * t) (inward : d - c ≤ N * u)
    (elapsed : t + u ≤ 2) :
    2 * R / Real.sqrt 5 ≤ N := by
  have h := budget ht hu hN outward inward le_rfl le_rfl elapsed
  rw [mul_div_assoc]
  linarith

/-- In a flat chart with comoving unit patches use comoving projections.
For each leg assume the integrated optical bound with a lower bound on
the radius throughout that leg. Endpoint radii alone would not suffice.
This allows a changing radius and different lapse caps on the two legs. -/
theorem varying_radius {R r s a b c d t u n m N B : ℝ}
    (ha : 1 / Real.sqrt 5 ≤ a) (hb : b ≤ -(1 / Real.sqrt 5))
    (hc : c ≤ -(1 / Real.sqrt 5)) (hd : 1 / Real.sqrt 5 ≤ d)
    (hR : 0 ≤ R) (hr : R ≤ r) (hs : R ≤ s)
    (ht : 0 ≤ t) (hu : 0 ≤ u) (hN : 0 ≤ N)
    (outward : r * (a - b) ≤ n * t) (inward : s * (d - c) ≤ m * u)
    (hn : n ≤ N) (hm : m ≤ N) (elapsed : t + u ≤ B) :
    4 * R / Real.sqrt 5 ≤ N * B := by
  have h := budget ht hu hN outward inward hn hm elapsed
  have hx : 0 ≤ 1 / Real.sqrt 5 := div_nonneg zero_le_one (Real.sqrt_nonneg _)
  have h₁ := mul_le_mul hr (show 2 * (1 / Real.sqrt 5) ≤ a - b by linarith)
    (by linarith) (hR.trans hr)
  have h₂ := mul_le_mul hs (show 2 * (1 / Real.sqrt 5) ≤ d - c by linarith)
    (by linarith) (hR.trans hs)
  rw [div_eq_mul_one_div]
  linarith

/-- The conservative radius floor 1.575 already requires a cap above 1.4. -/
theorem calibrated {R N : ℝ} (floorR : 63 / 40 ≤ R)
    (peak : 2 * R / Real.sqrt 5 ≤ N) : 7 / 5 < N := by
  have hs : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hu : Real.sqrt 5 < 9 / 4 := by nlinarith
  apply lt_of_lt_of_le _ peak
  apply (lt_div_iff₀ (Real.sqrt_pos.2 (by norm_num : (0 : ℝ) < 5))).2
  linarith

theorem excludes_unit_cap {R N : ℝ} (floorR : 63 / 40 ≤ R)
    (peak : 2 * R / Real.sqrt 5 ≤ N) (unit : N ≤ 1) : False := by
  linarith [calibrated floorR peak]

/-- The sharper chord estimate in PATCH.md and a radius floor of 1.11.
The effective cap must exceed 1.08, ruling out unit speed in this chart. -/
theorem chord_peak {R d e t u n m N : ℝ}
    (floorR : 111 / 100 ≤ R) (hd : 973 / 1000 * R ≤ d) (he : 973 / 1000 * R ≤ e)
    (ht : 0 ≤ t) (hu : 0 ≤ u) (hN : 0 ≤ N)
    (outward : d ≤ n * t) (inward : e ≤ m * u)
    (hn : n ≤ N) (hm : m ≤ N) (elapsed : t + u ≤ 2) :
    108 / 100 < N := by
  linarith [budget ht hu hN outward inward hn hm elapsed]

/-- Conditional on a minus at 14 and independent fourth winners, assume
the following word probabilities given the sign probability q at 5.
The decoder sees only 13's return word. Its probabilities of guessing
pulse zero are indexed in the order 28, 30, 40, 50, 52. -/
noncomputable def guessZero (q : ℝ) (d : Fin 5 → ℝ) : ℝ :=
  (1 + q) / 16 * (d 0 + d 1) + 3 / 4 * d 2 + (1 - q) / 16 * (d 3 + d 4)

/-- Mean accuracy for two equiprobable pulses under the same decision rule. -/
noncomputable def accuracy (q₀ q₁ : ℝ) (d : Fin 5 → ℝ) : ℝ :=
  (guessZero q₀ d + (1 - guessZero q₁ d)) / 2

theorem accuracy_bound {q₀ q₁ : ℝ} {d : Fin 5 → ℝ}
    (hq : q₁ ≤ q₀) (hd : ∀ i, 0 ≤ d i ∧ d i ≤ 1) :
    accuracy q₀ q₁ d ≤ 1 / 2 + (q₀ - q₁) / 16 := by
  have h : 0 ≤ 2 - (d 0 + d 1) + (d 3 + d 4) := by
    linarith only [(hd 0).2, (hd 1).2, (hd 3).1, (hd 4).1]
  unfold accuracy guessZero
  linarith only [mul_nonneg (sub_nonneg.mpr hq) h]

/-- Guess zero on 28 and 30, one on 50 and 52. Either guess works on 40. -/
theorem accuracy_attained (q₀ q₁ : ℝ) {d : Fin 5 → ℝ}
    (h₀ : d 0 = 1) (h₁ : d 1 = 1) (h₃ : d 3 = 0) (h₄ : d 4 = 0) :
    accuracy q₀ q₁ d = 1 / 2 + (q₀ - q₁) / 16 := by
  unfold accuracy guessZero
  rw [h₀, h₁, h₃, h₄]
  ring

assert_no_sorry budget
assert_no_sorry patch_peak
assert_no_sorry varying_radius
assert_no_sorry calibrated
assert_no_sorry excludes_unit_cap
assert_no_sorry chord_peak
assert_no_sorry accuracy_bound
assert_no_sorry accuracy_attained

end UnisonRelay.Echo
