import Mathlib.Tactic

namespace OPH.FiniteRimChoice

/-- Starting capacity slack, any increase of the volume-dependent ceiling and
unobserved entropy loss all count against a one-sided observed entropy gain. -/
theorem finite_area_budget (s₀ s₁ a₀ a₁ cap₀ cap₁ η slack drift loss measured : ℝ)
    (reference : cap₀ - (s₀ + η * a₀) ≤ slack)
    (later : s₁ + η * a₁ ≤ cap₁)
    (volume : cap₁ - cap₀ ≤ drift)
    (entropy : measured - loss ≤ s₁ - s₀) :
    η * (a₁ - a₀) ≤ slack + drift + loss - measured := by
  linarith

/-- Exact opposed changes of the mean of one stationary mounted meter
convert a strict area decrease on one side into a strict rise on the other. -/
theorem opposite_finite_readings (aMinus a₀ aPlus η error gain : ℝ)
    (positive : 0 < η) (credit : error < gain)
    (opposed : aPlus - a₀ = -(aMinus - a₀))
    (ceiling : η * (aMinus - a₀) ≤ error - gain) :
    a₀ < aPlus := by
  have product_neg : η * (aMinus - a₀) < 0 := lt_of_le_of_lt ceiling (sub_neg.mpr credit)
  have h : aMinus - a₀ < 0 := by
    by_contra! nonneg
    exact (not_lt_of_ge (mul_nonneg positive.le nonneg)) product_neg
  linarith

end OPH.FiniteRimChoice
