import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two-record visibility loss and complementary work readings.
The mode calibration and trial-by-trial balance are separate hypotheses. -/

namespace ReciprocalSeam.Row02.LightBalance.Fringe
set_option autoImplicit false

variable {J : Type*} [Fintype J]

/-- The c2 turn calibration gives the double-angle loss without a small-angle limit. -/
theorem double_turn {θ h Ω : ℝ} (cal : Real.sin θ = h * Ω) :
    1 - Real.cos (2 * θ) = 2 * h^2 * Ω^2 := by
  rw [Real.cos_two_mul_eq_one_sub, cal]
  ring

/-- The sum identity holds even for signed weights. No single-frequency
assumption is needed to read the second moment. -/
theorem two_record_loss (q Ω θ : J → ℝ) {h D2 : ℝ}
    (cal : ∀ j, 1 - Real.cos (2 * θ j) = 2 * h^2 * (Ω j)^2)
    (loss : D2 = ∑ j, q j * (1 - Real.cos (2 * θ j))) :
    D2 = 2 * h^2 * ∑ j, q j * (Ω j)^2 := by
  rw [loss, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  rw [cal j]
  ring

/-- With nonnegative populations, a resolved loss requires a positive second moment. -/
theorem positive_weighted_square (q Ω θ : J → ℝ) {h D2 : ℝ}
    (nonneg : ∀ j, 0 ≤ q j)
    (cal : ∀ j, Real.sin (θ j) = h * Ω j)
    (loss : D2 = ∑ j, q j * (1 - Real.cos (2 * θ j))) (pos : 0 < D2) :
    0 < ∑ j, q j * (Ω j)^2 := by
  have eq := two_record_loss q Ω θ (fun j => double_turn (cal j)) loss
  have nn : 0 ≤ ∑ j, q j * (Ω j)^2 :=
    Finset.sum_nonneg fun j _ => mul_nonneg (nonneg j) (sq_nonneg _)
  exact nn.lt_of_ne fun hz => pos.ne' (by rw [eq, ← hz, mul_zero])

/-- If each trial closes at the same total, both ledgers have the same
weighted squared deviations about complementary centres. -/
theorem complementary_deviations (w field other : J → ℝ) (k m : ℝ)
    (balance : ∀ j, field j + other j = k) :
    (∑ j, w j * (field j - m)^2) = ∑ j, w j * (other j - (k - m))^2 := by
  apply Finset.sum_congr rfl
  intro j _
  rw [← balance j]
  ring

assert_no_sorry double_turn
assert_no_sorry two_record_loss
assert_no_sorry positive_weighted_square
assert_no_sorry complementary_deviations

end ReciprocalSeam.Row02.LightBalance.Fringe
