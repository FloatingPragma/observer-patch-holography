import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A bound on a declared copied-input record interface. It is not an
identification of this interface with an effective horizon. -/
namespace OPH.OW28.CopyCapacity

theorem log_twenty_lower : (11 : ℝ) / 5 ≤ Real.log 20 := by
  have h₂ := Real.one_sub_inv_le_log_of_pos (show (0 : ℝ) < 2 by norm_num)
  have h₅ := Real.one_sub_inv_le_log_of_pos (show (0 : ℝ) < 5 / 4 by norm_num)
  norm_num at h₂ h₅
  have decompose : Real.log 20 = 4 * Real.log 2 + Real.log (5 / 4) := by
    rw [show (20 : ℝ) = (2 : ℝ)^4 * (5 / 4) by norm_num,
      Real.log_mul (by norm_num) (by norm_num), Real.log_pow]
    norm_num
  rw [decompose]
  linarith

/-- C is the number of stations; twenty choices in each group of five give
this log-cardinality once the exact decoder is a left inverse. -/
theorem copied_exceeds_quarter_area (C pixel : ℝ) (hC : 0 < C)
    (hp : pixel ≤ 17 / 10) :
    C * pixel / 4 < C * Real.log 20 / 5 := by
  have ha : pixel / 4 < Real.log 20 / 5 := by linarith [log_twenty_lower]
  linarith [mul_lt_mul_of_pos_left ha hC]

/-- Correct decoding of every allowed input word lower-bounds the number
of different retained observable records, regardless of its probability. -/
theorem readable_card {Word Record : Type} [Fintype Word] [Fintype Record]
    (encoded : Word → Record) (decoded : Record → Word)
    (h : Function.LeftInverse decoded encoded) :
    Fintype.card Word ≤ Fintype.card Record :=
  Fintype.card_le_of_injective encoded h.injective

assert_no_sorry copied_exceeds_quarter_area
assert_no_sorry readable_card
end OPH.OW28.CopyCapacity
