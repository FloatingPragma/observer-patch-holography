import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Exact comparisons for specified record interfaces, not horizon attachment. -/
namespace OPH.OW28.DirectCode

/-- On freely variable source coordinates a fact independently recoverable
by both readers depends only on the coordinates they have in common. -/
theorem shared_factor {I A B : Type*} (s t : Set I) (f : (I → A) → B)
    (hs : ∀ x y : I → A, (∀ i ∈ s, x i = y i) → f x = f y)
    (ht : ∀ x y : I → A, (∀ i ∈ t, x i = y i) → f x = f y)
    (x y : I → A) (h : ∀ i ∈ s ∩ t, x i = y i) : f x = f y := by
  classical
  let z : I → A := fun i => if i ∈ s then x i else y i
  calc
    f x = f z := hs x z (by intro i hi; simp [z, hi])
    _ = f y := ht z y (by
      intro i hit
      by_cases his : i ∈ s
      · simpa [z, his] using h i ⟨his, hit⟩
      · simp [z, his])

/-- A strict native schedule that consumes two distinct sites for each
birth, never reusing either site, fits at most C/2 births. -/
theorem matching_uses_two (k C : ℕ) (endpoints : Fin k × Bool → Fin C)
    (h : Function.Injective endpoints) : 2 * k ≤ C := by
  have hc := Fintype.card_le_of_injective endpoints h
  simpa [Nat.mul_comm] using hc

/-- If one allowed continuation erases the distinction, a zero-error code
cannot contain both inputs, no matter how other continuations read them. -/
theorem common_output_blocks_pair {X Y : Type*} (read : X → Y)
    (x y : X) (same : read x = read y) (different : x ≠ y) :
    ¬ ∃ decode : Y → X, decode (read x) = x ∧ decode (read y) = y := by
  rintro ⟨d, dx, dy⟩
  exact different (dx.symm.trans ((congrArg d same).trans dy))

/-- Also applies to an identical output law with an error tolerance
below 1/2: the two disjoint success events cannot both be large enough. -/
theorem identical_law_blocks_pair (p q e : ℝ)
    (hs : p + q ≤ 1) (he : e < 1 / 2) :
    ¬ (1 - e ≤ p ∧ 1 - e ≤ q) := by
  rintro ⟨hp, hq⟩
  linarith

theorem log_two_upper : Real.log 2 ≤ (319 : ℝ) / 420 := by
  have a := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 5 / 4 by norm_num)
  have b := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 6 / 5 by norm_num)
  have c := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 7 / 6 by norm_num)
  have d := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 8 / 7 by norm_num)
  rw [show (2 : ℝ) = (5 / 4) * (6 / 5) * (7 / 6) * (8 / 7) by norm_num]
  iterate 3 rw [Real.log_mul (by positivity) (by positivity)]
  linarith

/-- Even perfect readout of the admitted two-term sharp primary births
does not supply the proposed screen capacity. No assertion about additional
coherent, material or field records is part of this bound. -/
theorem primary_bits_below_quarter_area (C k P : ℝ)
    (hC : 0 < C) (hk : 2 * k ≤ C) (hP : 8 / 5 ≤ P) :
    k * Real.log 2 < C * P / 4 := by
  have hn : 0 ≤ Real.log (2 : ℝ) := Real.log_nonneg (by norm_num)
  have hu : Real.log 2 / 2 < P / 4 := by linarith [log_two_upper]
  have hm := mul_le_mul_of_nonneg_right hk hn
  have hf := mul_lt_mul_of_pos_left hu hC
  linarith only [hm, hf]

assert_no_sorry shared_factor
assert_no_sorry matching_uses_two
assert_no_sorry common_output_blocks_pair
assert_no_sorry identical_law_blocks_pair
assert_no_sorry primary_bits_below_quarter_area
end OPH.OW28.DirectCode
