import Mathlib.Data.Int.Basic
import Mathlib.Tactic

/-! Integer lifts of the restored paid turn at the parked optical catch X.
The exterior values are arbitrary apart from the stated balances and residues. -/
namespace OPH.OpticalGrowth

theorem compatible_split (l r : ℤ) (sum : l + r = -8) :
    (l % 3 = 0 ∧ r % 3 = 1) ↔ ∃ n : ℤ, l = 3*n ∧ r = -8 - 3*n := by
  constructor
  · rintro ⟨hl, _⟩
    exact ⟨l / 3, by omega, by omega⟩
  · rintro ⟨n, rfl, rfl⟩; omega

/-- At least one outlet is at or below −5. The optimum split is unique. -/
theorem first_drop (l r : ℤ) (sum : l+r = -8) (left : l % 3 = 0) :
    (l ≤ -5 ∨ r ≤ -5) ∧ ((-5 ≤ l ∧ -5 ≤ r) ↔ l = -3 ∧ r = -5) := by omega

/-- The other X payee, D, reads −1. Thus the complete −3 deposit can be
delivered on a single door only to L, and at this one calibration. -/
theorem only_complete (l r : ℤ) (sum : l+r = -8) (left : l % 3 = 0) :
    ((-1 : ℤ) = -3 ∨ l = -3 ∨ r = -3) ↔ l = -3 ∧ r = -5 := by omega

theorem descending_step {prev curr a b : ℤ} (fall : curr < prev)
    (turn : 3*curr = prev+a+b) : a < curr ∨ b < curr := by omega

/-- A chain of paid contacts starting at X. Its length bounds working
distance from above; no proper distance or elapsed time is assumed. -/
inductive Steps {V : Type*} (E : V → V → Prop) (x : V) : ℕ → V → Prop where
  | start : Steps E x 0 x
  | pay {i u v} : Steps E x i u → E u v → Steps E x (i+1) v

/-- Each additional completely open working layer forces a lower reading.
Every full turn contains the preceding neighbour and two other payees. -/
theorem deeper {V : Type*} (E : V → V → Prop) (h : V → ℤ) (x : V) (depth : ℕ)
    (start : h x = -3) (first : ∃ v, E x v ∧ h v ≤ -5)
    (working : ∀ j < depth, ∀ p u, E p u → Steps E x (j+1) u →
      ∃ v w, E u v ∧ E u w ∧ 3*h u = h p + h v + h w) :
    ∀ j ≤ depth, ∃ p u, E p u ∧ Steps E x (j+1) u ∧ h u < h p ∧ h u ≤ -5 - (j : ℤ) := by
  intro j
  induction j with
  | zero =>
    intro _
    obtain ⟨v, ev, hv⟩ := first
    exact ⟨x, v, ev, .pay .start ev, by omega, by simpa⟩
  | succ j ih =>
    intro hj
    obtain ⟨p, u, e, path, lt, low⟩ := ih (by omega)
    obtain ⟨v, w, ev, ew, turn⟩ := working j (by omega) p u e path
    rcases descending_step lt turn with hv | hw
    · exact ⟨u, v, ev, .pay path ev, hv, by omega⟩
    · exact ⟨u, w, ew, .pay path ew, hw, by omega⟩

end OPH.OpticalGrowth
