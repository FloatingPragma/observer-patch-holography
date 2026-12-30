import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.SourceNormalization

/-- One conservative job pays a unit at the adjacent home and advances the
payer's ready door. A complete three-door cycle eliminates all three unknown
phase energies. The common tolerance is in energy units per transfer. -/
theorem three_payments (a b c d p q r ε : ℝ)
    (hab : |b-a+q-p| ≤ ε) (hac : |c-a+r-q| ≤ ε) (had : |d-a+p-r| ≤ ε) :
    |a-(b+c+d)/3| ≤ ε := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hab
  obtain ⟨h₃,h₄⟩ := abs_le.mp hac
  obtain ⟨h₅,h₆⟩ := abs_le.mp had
  exact abs_le.mpr ⟨by linarith,by linarith⟩

/-- The measured patch supplies a nonnegative vector of visit weights.
For e the local mean-value residual and b the boundary calibration error,
the linear identity is the checked transpose solve on this graph. -/
theorem source_error {I B : Type*} [Fintype I] [Fintype B]
    (visit e : I → ℝ) (exit b : B → ℝ) (δ ε excess : ℝ)
    (hv : ∀ i, 0 ≤ visit i) (hb : ∀ j, 0 ≤ exit j)
    (he : ∀ i, |e i| ≤ δ) (hr : ∀ j, |b j| ≤ ε)
    (budget : excess = (∑ i, visit i * e i) + ∑ j, exit j * b j) :
    |excess| ≤ (∑ i, visit i)*δ + (∑ j, exit j)*ε := by
  rw [budget]
  refine (abs_add_le ..).trans (add_le_add ?_ ?_)
  · rw [Finset.sum_mul]
    refine (Finset.abs_sum_le_sum_abs ..).trans (Finset.sum_le_sum fun i _ => ?_)
    rw [abs_mul,abs_of_nonneg (hv i)]
    exact mul_le_mul_of_nonneg_left (he i) (hv i)
  · rw [Finset.sum_mul]
    refine (Finset.abs_sum_le_sum_abs ..).trans (Finset.sum_le_sum fun j _ => ?_)
    rw [abs_mul,abs_of_nonneg (hb j)]
    exact mul_le_mul_of_nonneg_left (hr j) (hb j)

assert_no_sorry three_payments
assert_no_sorry source_error

end OPH.SourceNormalization
