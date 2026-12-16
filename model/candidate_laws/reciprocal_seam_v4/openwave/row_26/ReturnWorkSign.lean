import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Field work conditional on the two resonant material handoffs and
the signed rates at launch on separate stopped copies. The apparatus
must establish the handoffs, the price convention and the rate law. -/

namespace ReciprocalSeam.ReturnWorkSign

/-- Free electric increments u, v and transfers j, −j. -/
noncomputable def work (χ j E₁ E₂ u v : ℝ) : ℝ :=
  χ * (j * (2 * E₁ + j - u) - j * (2 * E₂ - j - v))

theorem resonant (χ j e₀ E₁ E₂ u v : ℝ)
    (first : E₁ = e₀ + u) (second : E₂ = E₁ + j + v)
    (outward : 2 * E₁ + j = 0) (back : 2 * E₂ - j = 0) :
    v = 0 ∧ work χ j E₁ E₂ u v = χ * j * (e₀ + j / 2) := by
  have hv : v = 0 := by linarith only [second, outward, back]
  have hu : u = -(e₀ + j / 2) := by linarith only [first, outward]
  refine ⟨hv, ?_⟩
  unfold work
  rw [outward, back, hv, hu]
  ring

/-- p and o are the launch hop and odd probabilities in a common calibration. -/
theorem from_rates (χ j e₀ E₁ E₂ u v g p o : ℝ)
    (first : E₁ = e₀ + u) (second : E₂ = E₁ + j + v)
    (outward : 2 * E₁ + j = 0) (back : 2 * E₂ - j = 0)
    (hp : 0 < p) (rate : g * (1 / 2 - o) = p * χ * j * (e₀ + j / 2)) :
    work χ j E₁ E₂ u v = g * (1 / 2 - o) / p := by
  rw [(resonant χ j e₀ E₁ E₂ u v first second outward back).2,
      eq_div_iff hp.ne', rate]
  ring

/-- Opposite BK and DL jumps, with launch readings −2+t and 2. -/
theorem pair (χ t : ℝ) :
    χ * 4 * ((-2 + t) + 4 / 2) + χ * (-4) * (2 + (-4) / 2) = 4 * χ * t := by
  ring

/-- On the ±1 arms some residual is at least 4χ for any common payment. -/
theorem payment_bound (χ payment : ℝ) :
    4 * χ ≤ |4 * χ + payment| ∨ 4 * χ ≤ |-4 * χ + payment| := by
  rcases le_total 0 payment with h | h
  · left
    exact le_trans (by linarith only [h]) (le_abs_self _)
  · right
    exact le_trans (by linarith only [h]) (neg_le_abs _)

theorem no_common_payment (χ payment : ℝ) (hχ : 0 < χ) :
    ¬ (4 * χ + payment = 0 ∧ -4 * χ + payment = 0) := by
  rintro ⟨p, n⟩
  linarith only [p, n, hχ]

assert_no_sorry resonant
assert_no_sorry from_rates
assert_no_sorry pair
assert_no_sorry payment_bound
assert_no_sorry no_common_payment

end ReciprocalSeam.ReturnWorkSign
