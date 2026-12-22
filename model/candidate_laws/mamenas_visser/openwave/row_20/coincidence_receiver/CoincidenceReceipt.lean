import Mathlib

namespace OPH.MamenasVisser.CoincidenceReceipt

/-- Conditional joint detector weight at phase amplitude c, with the sign
    chosen by the key and both station readings. -/
noncomputable def outcomeWeight (c : ℝ) (key near far : Bool) : ℝ :=
  (1 + (if (near.xor far) = key then c else -c)) / 4

/-- Either key gives the same local far reading on the equipped plane. -/
theorem far_marginal (c : ℝ) (key far : Bool) :
    outcomeWeight c key false far + outcomeWeight c key true far = 1 / 2 := by
  cases key <;> cases far <;> simp [outcomeWeight] <;> ring

/-- The near read is fair too, before either reading is communicated. -/
theorem near_marginal (c : ℝ) (key near : Bool) :
    outcomeWeight c key near false + outcomeWeight c key near true = 1 / 2 := by
  cases key <;> cases near <;> simp [outcomeWeight] <;> ring

/-- With both readouts the parity decoder uses precisely the two matching
    outcomes. The held c = 1/2 plate consequently gives three quarters. -/
theorem parity_agreement (c : ℝ) (key : Bool) :
    outcomeWeight c key false key + outcomeWeight c key true (!key) = (1 + c) / 2 := by
  cases key <;> simp [outcomeWeight] <;> ring

/-- The exact zero-dephasing decoder makes no error on the matching pairs. -/
theorem full_quadrature_recovery (key : Bool) :
    outcomeWeight 1 key false (!key) + outcomeWeight 1 key true key = 0 := by
  cases key <;> norm_num [outcomeWeight]

/-- An independent accepted-share rate multiplies agreement and error
    equally. A completely erased transmission leaves zero available joint keys. -/
theorem compared_receipt_weight (c accepted : ℝ) (key : Bool) :
    accepted * outcomeWeight c key false key
      + accepted * outcomeWeight c key true (!key) = accepted * (1 + c) / 2 := by
  rw [← mul_add, parity_agreement]
  ring

end OPH.MamenasVisser.CoincidenceReceipt
