import Mathlib.Tactic

namespace OPH.MamenasVisser.MeasuredExchange

/-- An involutive observable decomposes its action into even and odd readings. -/
theorem measured_sign_decomposition {R : Type*} [Ring R] (s : R) (h : s*s=1) :
    (1-s)*(1+s)=0 ∧ (1-s)*(1-s)=2*(1-s) := by
  constructor <;> noncomm_ring [h]

/-- Squared triangle and Cauchy bounds from the endpoint and edge instruments. -/
theorem measured_path_cost {weight cost : ℝ} (h : 0 < weight)
    (hobs : 2 ≤ 4*weight*cost) : 1/(2*weight) ≤ cost := by
  apply (div_le_iff₀ (by positivity : 0 < 2*weight)).2
  linarith [show cost*(2*weight)=2*weight*cost by ring]

theorem two_arc_cost {a b x y : ℝ} (ha : 0<a) (hb : 0<b)
    (h₁ : 2≤4*a*x) (h₂ : 2≤4*b*y) : 1/(2*a)+1/(2*b) ≤ x+y :=
  add_le_add (measured_path_cost ha h₁) (measured_path_cost hb h₂)

theorem distinguish_pinned_minima {near far l u : ℝ}
    (a : l ≤ near) (b : far ≤ u) (c : u < l) : far < near := by linarith

theorem gapless_rest_cannot_calibrate (scale : ℝ) {measured : ℝ} (h : 0<measured) :
    scale*0 ≠ measured := by simpa using ne_of_lt h

/-- Twice-negative return probability interpolates between the two material parities. -/
theorem parity_response (x p : ℝ) :
    (1-p)*(2+2*x) + p*(2-2*x) = 2+2*x-4*x*p := by ring

end OPH.MamenasVisser.MeasuredExchange
