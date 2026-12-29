import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.LocalTickets

/-- The two dates assigned to one matched working payment. -/
structure Flight where
  issue : ℝ
  receipt : ℝ

def duration (f : Flight) : ℝ := f.receipt - f.issue

/-- The replay puts a ticket's two local occurrences in one block. Distinct
    tickets in local order belong to ordered blocks. Keeping each assigned
    width shorter than the block-end spacing preserves all such comparisons.
    A prescribed receipt date can be used as that block's end. -/
theorem dates_in_ordered_blocks {ι : Type*} (block : ι → ℕ)
    (finish : ℕ → ℝ) (width : ι → ℝ) {gap : ℝ}
    (separated : ∀ ⦃i j⦄, block i < block j → gap ≤ finish (block j) - finish (block i))
    (positive : ∀ i, 0 < width i) (room : ∀ i, width i < gap) :
    ∃ date : ι → Flight,
      (∀ i, (date i).receipt = finish (block i) ∧
        duration (date i) = width i ∧ (date i).issue < (date i).receipt) ∧
      ∀ ⦃i j⦄, block i < block j → (date i).receipt < (date j).issue := by
  refine ⟨fun i => ⟨finish (block i) - width i, finish (block i)⟩, ?_, ?_⟩
  · intro i
    refine ⟨rfl, ?_, ?_⟩
    · change finish (block i) - (finish (block i) - width i) = width i
      linarith
    · change finish (block i) - width i < finish (block i)
      linarith only [positive i]
  · intro i j before
    change finish (block i) < finish (block j) - width j
    linarith only [separated before, room j]

/-- A single positive scale puts every width of a bounded positive profile
    in the open room left by the anchored receipt dates. -/
theorem common_scale {ι : Type*} (profile : ι → ℝ) {cap gap : ℝ}
    (cap_pos : 0 < cap) (gap_pos : 0 < gap)
    (bounded : ∀ i, 0 < profile i ∧ profile i ≤ cap) :
    ∃ scale : ℝ, 0 < scale ∧ ∀ i, 0 < scale * profile i ∧ scale * profile i < gap := by
  let scale := (gap / 2) / cap
  have hs : 0 < scale := div_pos (half_pos gap_pos) cap_pos
  have eqn : scale * cap = gap / 2 := div_mul_cancel₀ _ (ne_of_gt cap_pos)
  refine ⟨scale, hs, fun i => ⟨mul_pos hs (bounded i).1, ?_⟩⟩
  have upper := mul_le_mul_of_nonneg_left (bounded i).2 (le_of_lt hs)
  linarith only [eqn, upper, gap_pos]

/-- Each of three senders pays its early ticket before its late one. Each
    receiver accepts a late ticket before the *next sender's* early ticket.
    The three signed receiver gaps have measured lower bounds in the stated
    common dating. A strictly positive total issue gap survives the sum. -/
theorem cyclic_differential {a₀ a₁ a₂ b₀ b₁ b₂ : Flight} {g₀ g₁ g₂ : ℝ}
    (s₀ : a₀.issue < b₀.issue) (s₁ : a₁.issue < b₁.issue) (s₂ : a₂.issue < b₂.issue)
    (r₀ : g₀ ≤ a₁.receipt - b₀.receipt) (r₁ : g₁ ≤ a₂.receipt - b₁.receipt)
    (r₂ : g₂ ≤ a₀.receipt - b₂.receipt) :
    g₀ + g₁ + g₂ <
      duration a₀ + duration a₁ + duration a₂ - (duration b₀ + duration b₁ + duration b₂) := by
  unfold duration
  linarith only [s₀, s₁, s₂, r₀, r₁, r₂]

assert_no_sorry dates_in_ordered_blocks
assert_no_sorry common_scale
assert_no_sorry cyclic_differential

end OPH.LocalTickets
