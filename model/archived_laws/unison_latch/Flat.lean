import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# A strictly positive loop remainder after a flat opening

Assume identity opening links, zero opening electric level, central
transfers, and a drift of 1/3. Given the oriented sum k of the five
transfer records around a pentagon, its triplet and doublet turn by
k/9 and −k/6. Use the normalized trace and the pentagon weight 6/5.

The result concerns the scalar remainder in Loom's corrected energy
after the kinetic impulse. The reduction to these angles and prices
is a hypothesis. The proof neither infers a material source nor rules
out another choice of energy.
-/

namespace UnisonLatch.Flat

noncomputable section

open Real

/-- Potential increase minus the endpoint trapezoid for a single phase. -/
def gap (θ : ℝ) : ℝ := 1 - cos θ - θ * sin θ / 2

theorem gap_even (θ : ℝ) : gap (-θ) = gap θ := by
  simp [gap]

theorem gap_half_angle (t : ℝ) :
    gap (2 * t) = 2 * sin t * (sin t - t * cos t) := by
  unfold gap
  rw [cos_two_mul_eq_one_sub, sin_two_mul]
  ring

theorem gap_pos (θ : ℝ) (hne : 0 < |θ|) (hsmall : |θ| ≤ 1) :
    0 < gap θ := by
  have he : gap θ = gap |θ| := by
    rcases le_total 0 θ with h | h
    · rw [abs_of_nonneg h]
    · rw [abs_of_nonpos h, gap_even]
  let t := |θ| / 2
  have ht : 0 < t := half_pos hne
  have hu : t < π / 2 := by
    unfold t
    linarith [two_le_pi]
  have hc : 0 < cos t := cos_pos_of_mem_Ioo ⟨by linarith, hu⟩
  have hs : 0 < sin t := sin_pos_of_pos_of_lt_pi ht (by linarith)
  have hh := lt_tan ht hu
  rw [tan_eq_sin_div_cos, lt_div_iff₀ hc] at hh
  have hθ : |θ| = 2 * t := by unfold t; ring
  rw [he, hθ, gap_half_angle]
  exact mul_pos (mul_pos two_pos hs) (sub_pos.mpr hh)

/-- Contribution of a single L0 pentagon with signed circulation k. -/
def pentagon (k : ℝ) : ℝ :=
  (3 * gap (k / 9) + 2 * gap (-k / 6)) * 6 / 25

theorem pentagon_pos (k : ℝ) (hne : k ≠ 0) (hbound : |k| ≤ 5) :
    0 < pentagon k := by
  have hp : 0 < |k| := abs_pos.mpr hne
  have h₉ : 0 < |k / 9| ∧ |k / 9| ≤ 1 := by
    rw [abs_div, abs_of_pos (by norm_num : (0:ℝ) < 9)]
    constructor <;> linarith
  have h₆ : 0 < |-k / 6| ∧ |-k / 6| ≤ 1 := by
    rw [abs_div, abs_neg, abs_of_pos (by norm_num : (0:ℝ) < 6)]
    constructor <;> linarith
  unfold pentagon
  linarith [gap_pos _ h₉.1 h₉.2, gap_pos _ h₆.1 h₆.2]

theorem pentagon_nonneg (k : ℝ) (hbound : |k| ≤ 5) :
    0 ≤ pentagon k := by
  by_cases h : k = 0
  · simp [h, pentagon, gap]
  · exact (pentagon_pos k h hbound).le

/-- A nonzero circulation in one recorded face suffices. Opposite
directions on other faces cannot cancel the discrepancy. -/
theorem total_pos {ι : Type*} (faces : Finset ι) (k : ι → ℝ)
    (bound : ∀ i ∈ faces, |k i| ≤ 5) (witness : ∃ i ∈ faces, k i ≠ 0) :
    0 < ∑ i ∈ faces, pentagon (k i) := by
  obtain ⟨j, hj, hne⟩ := witness
  exact Finset.sum_pos' (fun i hi => pentagon_nonneg _ (bound i hi))
    ⟨j, hj, pentagon_pos _ hne (bound j hj)⟩

end

assert_no_sorry gap_even
assert_no_sorry gap_half_angle
assert_no_sorry gap_pos
assert_no_sorry pentagon_pos
assert_no_sorry pentagon_nonneg
assert_no_sorry total_pos

end UnisonLatch.Flat
