import Std

namespace ApertureRecords

/-- In a fixed preparation, opening either the left or the right mouth
leaves the complete scientific record unchanged at both positions of
the other shutter. This is a condition on four observed records. -/
def OneDoor {α : Type} (none left right both : α) : Prop :=
  (both = left ∧ right = none) ∨ (both = right ∧ left = none)

/-- Even a nonlinear reader, with its own fixed calibration for this
preparation and this pair, has zero mixed difference. Integer readings
can be the numerators of two-dwell differences at a common gain. -/
theorem cancellation {α : Type} {n l r p : α} (h : OneDoor n l r p) (f : α → Int) :
    f p - f l - f r + f n = 0 := by
  rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> omega

/-- A nonzero observed contrast requires a discrepancy on one of the
four arms. The constant four is sharp for opposite arm errors. -/
theorem stability {α : Type} {n l r p : α} (h : OneDoor n l r p) (f : α → Int)
    (a b c d ε : Int)
    (hn : -ε ≤ a - f n ∧ a - f n ≤ ε)
    (hl : -ε ≤ b - f l ∧ b - f l ≤ ε)
    (hr : -ε ≤ c - f r ∧ c - f r ≤ ε)
    (hp : -ε ≤ d - f p ∧ d - f p ≤ ε) :
    -4*ε ≤ d - b - c + a ∧ d - b - c + a ≤ 4*ε := by
  have hzero := cancellation h f
  omega

end ApertureRecords
