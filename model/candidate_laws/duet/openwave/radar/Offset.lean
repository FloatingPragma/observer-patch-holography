import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# What can a pair release and a cut balance fix?

Work is normalized so a pair releases two units. The signed charge Q
and outward field D use the convention that their changes agree.
Local flux J is positive for outgoing work. Comparing J to a fixed
reading requires an independent calibration of the boundary account.
-/

namespace OPH.Duet.Offset

/-- A normalized release fixes the sum. Every compatible pair of
assignments has a unique signed offset from the equal split. -/
theorem pair_split (negative positive : ℝ) :
    negative + positive = 2 ↔ ∃! c : ℝ, negative = 1 - c ∧ positive = 1 + c := by
  constructor
  · intro h
    refine ⟨positive - 1, ⟨by linarith, by ring⟩, ?_⟩
    intro c hc
    linarith [hc.2]
  · rintro ⟨c, ⟨hn, hp⟩, _⟩
    rw [hn, hp]
    ring

/-- The boundary correction cancels the change due to the signed
offset on every cut satisfying the stated difference law. The
initial values of charge and field may differ. -/
theorem compensated_change (c E₀ E₁ : ℝ) {Q₀ Q₁ D₀ D₁ : ℝ}
    (balance : Q₁ - Q₀ = D₁ - D₀) :
    (E₁ + c * Q₁ - c * D₁) - (E₀ + c * Q₀ - c * D₀) = E₁ - E₀ := by
  calc
    _ = E₁ - E₀ + c * ((Q₁ - Q₀) - (D₁ - D₀)) := by ring
    _ = E₁ - E₀ := by rw [balance, sub_self, mul_zero, add_zero]

/-- Keeping the same source W preserves continuity if the local
outward flux is shifted along with the density. -/
theorem shifted_flux (c E₀ E₁ q₀ q₁ W J : ℝ) :
    E₁ - E₀ = W - J ↔
      (E₁ + c * q₁) - (E₀ + c * q₀) = W - (J + c * (q₀ - q₁)) := by
  constructor <;> intro h <;> linarith

/-- A fixed flux comparison detects exactly the product of the offset
and the outgoing charge. At zero crossing it has no resolving power. -/
theorem same_flux (J c q₀ q₁ : ℝ) :
    J + c * (q₀ - q₁) = J ↔ c = 0 ∨ q₀ = q₁ := by
  rw [add_eq_left, mul_eq_zero, sub_eq_zero]

/-- One nonzero crossing suffices if the two predictions agree with
the same independently fixed flux. -/
theorem fixed_flux {J J' c q₀ q₁ : ℝ} (crossing : q₀ ≠ q₁)
    (shift : J' = J + c * (q₀ - q₁)) (agree : J' = J) : c = 0 :=
  ((same_flux J c q₀ q₁).mp (shift.symm.trans agree)).resolve_right crossing

assert_no_sorry pair_split
assert_no_sorry compensated_change
assert_no_sorry shifted_flux
assert_no_sorry same_flux
assert_no_sorry fixed_flux

end OPH.Duet.Offset
