import Mathlib

namespace OPH.Charge.EventBalance

/-- The two groups' average outlet gains are e and o. The measured calibration
cycles constrain their sums even if all six individual gains differ. -/
theorem two_windows {q₀ q₁ e o even odd : ℝ}
    (source₀ : 27 * q₀ = 14 * e + 13 * o)
    (source₁ : 27 * q₁ = 13 * e + 14 * o)
    (first : even = 3 * q₀ - 3 * e) (second : odd = 3 * q₀ - 3 * o) :
    even = -39 * (q₀ - q₁) ∧ odd = 42 * (q₀ - q₁) ∧
    odd - even = 81 * (q₀ - q₁) := by
  constructor
  · linarith
  constructor <;> linarith

/-- A shared start and a shared sink cancel. Each arm may incur a bounded
residual relative to a common predicted final bank reading. -/
theorem shared_meter {q₀ q₁ sink start common end₀ end₁ err₀ err₁ : ℝ}
    (left : q₀ = sink + end₀ - start) (right : q₁ = sink + end₁ - start)
    (bound₀ : |end₀ - common| ≤ err₀) (bound₁ : |end₁ - common| ≤ err₁) :
    |q₀ - q₁| ≤ err₀ + err₁ := by
  rw [abs_le] at bound₀ bound₁ ⊢
  constructor <;> linarith [bound₀.1, bound₀.2, bound₁.1, bound₁.2]

/-- With a common start/outlet and independent site meters, only the
stations with different final readings contribute to the comparison. -/
theorem labelled_remainder {ι : Type*} [Fintype ι] (d : Finset ι)
    (a b eps : ι → ℝ) (rest : ∀ i, i ∉ d → a i = b i)
    (bound : ∀ i ∈ d, |a i - b i| ≤ eps i) :
    |∑ i, (a i - b i)| ≤ ∑ i ∈ d, eps i := by
  classical
  have reduce : ∑ i ∈ d, (a i - b i) = ∑ i, (a i - b i) := by
    apply Finset.sum_subset (Finset.subset_univ d)
    intro i _ outside
    simp [rest i outside]
  rw [← reduce]
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum bound)

end OPH.Charge.EventBalance
