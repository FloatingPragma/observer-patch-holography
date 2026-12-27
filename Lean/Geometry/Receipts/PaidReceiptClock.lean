import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-!
# Three paid receipt comparisons admit no common rate and offset

**What is read.** Two observers each count the credits of their own book. Three paid paths join
an event of one book to an event of the other. An event is a triple of register, version of the
local book and credit count. The three paths of the certificate are, in this order,
`(0, 201, 100) → (3, 193, 95)`, `(3, 203, 100) → (0, 210, 104)` and
`(0, 218, 108) → (3, 207, 102)`.

**What is assumed.** A proposed account takes the credit count of the observer at register `0`
as the time of a chart and maps the credit count `c` of the observer at register `3` to
`rate * c + offset`, with one real rate and one real offset. A paid path runs forward in that
time (`PreservesReceipts`). The version of a book is a page number and enters no inequality.

**What follows.** The first two paths give `rate < 4/5` and the last two give `2 < rate`
(`incompatible_rate_bounds`), so no rate and offset exist (`no_common_affine_clock`). The module
holds the literal triples and reads no file. The reconstruction of the three paths from the
archived books of the run is a script of the data release.
-/

set_option autoImplicit false

namespace OPH.Receipts.PaidReceiptClock

/-- The three paid paths, written for the credit counts `100 → 95`, `100 → 104` and
`108 → 102`: each path runs forward in the chart time when the count `c` of the second observer
is mapped to `rate * c + offset`. -/
def PreservesReceipts (rate offset : ℝ) : Prop :=
  100 < rate * 95 + offset ∧
  rate * 100 + offset < 104 ∧
  108 < rate * 102 + offset

/-- Every rate and offset that preserve the three paid paths satisfy both `rate < 4/5` and
`2 < rate`. -/
theorem incompatible_rate_bounds (rate offset : ℝ)
    (h : PreservesReceipts rate offset) : rate < 4 / 5 ∧ 2 < rate := by
  obtain ⟨h₁, h₂, h₃⟩ := h
  constructor
  · linarith only [h₁, h₂]
  · linarith only [h₂, h₃]

/-- No real rate and offset preserve the three paid paths. -/
theorem no_common_affine_clock : ¬ ∃ rate offset : ℝ, PreservesReceipts rate offset := by
  rintro ⟨rate, offset, h⟩
  obtain ⟨hu, hl⟩ := incompatible_rate_bounds rate offset h
  linarith only [hu, hl]

#print axioms incompatible_rate_bounds
#print axioms no_common_affine_clock

end OPH.Receipts.PaidReceiptClock
