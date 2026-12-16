import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.BilinearMap
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional exterior recovery from a free face recurrence. The physical
chart must furnish the two row identities. The lower bound requires that
the hidden history and the zero history are both admissible launches. -/

namespace ReciprocalSeam.HiddenFace

variable {X : Type*} [AddCommGroup X] [Module ℝ X]
    (U : X →ₗ[ℝ] X) (t a b c d : X →ₗ[ℝ] ℝ)

/-- Four visits after an unobserved initial face reading. -/
def History (z₀ z₁ z₂ z₃ z₄ : X) : Prop :=
  z₂ = U z₁ - z₀ ∧ z₃ = U z₂ - z₁ ∧ z₄ = U z₃ - z₂

theorem two (hw : ∀ x, t (x + U x) = a x + b (U x))
    (z₁ z₂ : X) (step : z₂ = U z₁ - 0) :
    t (z₁ + z₂) = a z₁ + b z₂ := by
  rw [step, sub_zero, hw]

theorem four (hw : ∀ x, t (x + U x) = a x + b (U x))
    (ht : ∀ x, t x = c x + d (U x))
    (z₁ z₂ z₃ z₄ : X) (step₃ : z₃ = U z₂ - z₁) (step₄ : z₄ = U z₃ - z₂) :
    t (z₁ + z₂) = b z₁ + (a - d) z₂ + (b - c) z₃ - d z₄ := by
  have eq₃ : U z₂ = z₁ + z₃ := by rw [step₃]; abel
  have eq₄ : U z₃ = z₂ + z₄ := by rw [step₄]; abel
  have h := hw z₂
  have k := ht z₃
  rw [eq₃] at h
  rw [eq₄] at k
  simp only [map_add, LinearMap.sub_apply] at h k ⊢
  linarith only [h, k]

/-- Opposite bookings perturb visits two and three by −s and +s. -/
theorem booked_two (hw : ∀ x, t (x + U x) = a x + b (U x))
    (z₁ z₂ s : X) (step : z₂ = U z₁ - s) :
    t (z₁ + z₂) = a z₁ + b z₂ + (b - t) s := by
  have h := two U t a b hw z₁ (z₂ + s) (by simp [step])
  simp only [map_add, LinearMap.sub_apply] at h ⊢
  linarith only [h]

theorem booked_four (hw : ∀ x, t (x + U x) = a x + b (U x))
    (ht : ∀ x, t x = c x + d (U x))
    (z₁ z₂ z₃ z₄ s : X) (step₃ : z₃ = U z₂ - z₁ + s) (step₄ : z₄ = U z₃ - z₂) :
    t (z₁ + z₂) = b z₁ + (a - d) z₂ + (b - c) z₃ - d z₄ + (t - b) s := by
  have h := four U t a b c d hw ht (z₁ - s) z₂ z₃ z₄ (by rw [step₃]; abel) step₄
  simp only [map_add, map_sub, LinearMap.sub_apply] at h ⊢
  linarith only [h]

theorem current (l m : X →ₗ[ℝ] ℝ) (hm : ∀ x, m x = l (U x))
    (z₁ z₂ z₃ s : X) (step₃ : z₃ = U z₂ - z₁ + s) :
    l s = l (z₃ + z₁) - m z₂ := by
  rw [hm, step₃, ← map_sub]
  congr 1
  abel

/-- The four error budgets are on the four already combined scalar rows. -/
theorem error (x y z w X' Y' Z' W' e₁ e₂ e₃ e₄ : ℝ)
    (h₁ : |X' - x| ≤ e₁) (h₂ : |Y' - y| ≤ e₂)
    (h₃ : |Z' - z| ≤ e₃) (h₄ : |W' - w| ≤ e₄) :
    |X' + Y' + Z' - W' - (x + y + z - w)| ≤ e₁ + e₂ + e₃ + e₄ := by
  rw [abs_le] at *
  constructor <;> linarith

theorem hidden (h : X) : History U (U h) h 0 (-h) (-(U h)) := by
  simp [History]

/-- The fourth row alone distinguishes the hidden history from zero. -/
theorem fourth (ht : ∀ x, t x = c x + d (U x)) (h : X)
    (blind : c h = 0) (seen : t h ≠ 0) : d (-(U h)) ≠ 0 := by
  simpa only [ht h, blind, zero_add, map_neg, neg_ne_zero] using seen

/-- Even nonlinear decoders of the complete exterior panel fail if the
initial face is unrestricted and a direction is hidden as specified. -/
theorem no_three {Y : Type*} [AddCommGroup Y] [Module ℝ Y] (panel : X →ₗ[ℝ] Y)
    (h : X) (blind : panel h = 0) (seen : t h ≠ 0)
    (decode : Y → Y → Y → ℝ) :
    ¬ ∀ z₀ z₁ z₂ z₃ z₄, History U z₀ z₁ z₂ z₃ z₄ →
      decode (panel z₁) (panel z₂) (panel z₃) = t (z₁ + z₂) := by
  intro exact
  have dark := exact _ _ _ _ _ (hidden U h)
  have zero := exact _ _ _ _ _ (hidden U 0)
  simp [blind] at dark zero
  exact seen (dark.symm.trans zero)

assert_no_sorry two
assert_no_sorry four
assert_no_sorry booked_two
assert_no_sorry booked_four
assert_no_sorry current
assert_no_sorry error
assert_no_sorry hidden
assert_no_sorry fourth
assert_no_sorry no_three

end ReciprocalSeam.HiddenFace
