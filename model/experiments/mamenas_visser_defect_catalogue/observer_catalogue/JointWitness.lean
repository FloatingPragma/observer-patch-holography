import Mathlib.Tactic

namespace OPH.MamenasVisser.ObserverCatalogue

/-- The two commuting projectors have four joint spectral weights. Their
    intersection is the matched three-branch phase projector. -/
theorem fidelity_from_two_readings (both zOnly fOnly neither : ℝ)
    (hz : 0 ≤ zOnly) (hf : 0 ≤ fOnly) (hn : 0 ≤ neither)
    (normalized : both + zOnly + fOnly + neither = 1) :
    (both + zOnly) + (both + fOnly) - 1 ≤ both ∧
        both ≤ min (both + zOnly) (both + fOnly) := by
  constructor
  · linarith
  · exact le_min (by linarith) (by linarith)

/-- On either side of a nonempty cut the three constant words are
    orthonormal. The magnitudes of a product vector's projections onto
    those words have squared sums at most one on both sides. -/
theorem cut_product_bound (u v : Fin 3 → ℝ)
    (hu : ∑ i, (u i)^2 ≤ 1) (hv : ∑ i, (v i)^2 ≤ 1) :
    (∑ i, u i * v i)^2 / 3 ≤ (1 : ℝ)/3 := by
  have hc := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ u v
  have nonneg : 0 ≤ ∑ i, (v i)^2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  have hs := hc.trans (mul_le_mul hu hv nonneg (by norm_num))
  linarith

/-- The bound also holds for mixtures whose product terms have different cuts. -/
theorem biseparable_mixture_bound {n : ℕ} (weight fidelity : Fin n → ℝ)
    (positive : ∀ i, 0 ≤ weight i) (normalized : ∑ i, weight i = 1)
    (bound : ∀ i, fidelity i ≤ (1 : ℝ)/3) :
    ∑ i, weight i * fidelity i ≤ (1 : ℝ)/3 := by
  calc
    ∑ i, weight i * fidelity i ≤ ∑ i, weight i * (1 / 3) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (bound i) (positive i)
    _ = (1 : ℝ)/3 := by rw [← Finset.sum_mul, normalized, one_mul]

end OPH.MamenasVisser.ObserverCatalogue
