import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite consequences of the delay comparison. Calibration, identification
of the events and the projection hypothesis are given in DELAYS.md. -/
namespace Loom.Delays
open Finset

/-- If all strict sign patterns occur among the linear functionals
on a family of detector rows, those rows are independent. -/
theorem independent {n d : ℕ} (v : Fin n → Fin d → ℝ)
    (patterns : ∀ S : Fin n → Prop, ∃ L : (Fin d → ℝ) →ₗ[ℝ] ℝ,
       (∀ i, S i → 0 < L (v i)) ∧ (∀ i, ¬S i → L (v i) < 0)) :
    n ≤ d := by
  by_contra! small
  have h : ¬LinearIndependent ℝ v := by
    intro hv
    have bad := hv.fintype_card_le_finrank
    simp at bad
    omega
  obtain ⟨w, zero, nz⟩ := Fintype.not_linearIndependent_iff.mp h
  obtain ⟨L, pos, neg⟩ := patterns (fun i => 0 < w i)
  have vanish : ∑ i, w i * L (v i) = 0 := by
    simpa [map_sum, map_smul] using congrArg L zero
  have strict (i : Fin n) (hi : w i ≠ 0) : 0 < w i * L (v i) := by
    rcases lt_or_gt_of_ne hi with a | b
    · exact mul_pos_of_neg_of_neg a (neg i (not_lt.mpr a.le))
    · exact mul_pos b (pos i b)
  obtain ⟨i,hi⟩ := nz
  have good : 0 < ∑ j, w j * L (v j) := by
    apply sum_pos'
    · intro j _
      by_cases h0 : w j = 0
      · simp [h0]
      exact (strict j h0).le
    · exact ⟨i,mem_univ i,strict i hi⟩
  exact good.ne' vanish

/-- Readings with error e cannot reverse a comparison wider than 2e,
even with a detector-specific monotone calibration. -/
theorem protected_order {F : ℝ → ℝ} (mono : Monotone F)
    {x y a b e : ℝ} (xa : F x ≤ a+e) (yb : b-e ≤ F y)
    (sep : a+2*e < b) : x < y := by
  by_contra! h
  linarith [mono h]

/-- Matching opposite bearings must give the same pair sum. -/
theorem no_common_clock {F : ℝ → ℝ} (mono : StrictMono F)
    {a b c d : ℝ} (ac : a < c) (bd : b < d)
    (same : F a + F b = F c + F d) : False :=
  (add_lt_add (mono ac) (mono bd)).ne same

/-- If two detectors each place u before v and the other pair each
place v before u, at least one of the opposite-pair sums must fail.
Use protected_order separately at each detector before this step. -/
theorem reversed_pairs {a b c d e f g h : ℝ}
    (first : a + b = c + d) (second : e + f = g + h)
    (ae : a < e) (bf : b < f) (gc : g < c) (hd : h < d) : False := by
  linarith

/-- Removing one measurement when every diagonal leverage is one third. -/
theorem omitted {actual fitted rest : ℝ}
    (mix : fitted = actual/3 + rest) :
    actual - 3*rest/2 = 3*(actual-fitted)/2 := by linarith

assert_no_sorry independent
assert_no_sorry protected_order
assert_no_sorry no_common_clock
assert_no_sorry reversed_pairs
assert_no_sorry omitted
end Loom.Delays
