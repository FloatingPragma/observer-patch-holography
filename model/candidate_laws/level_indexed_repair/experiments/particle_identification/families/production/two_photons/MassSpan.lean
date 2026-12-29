import Mathlib.Tactic

namespace OPH.TwoPhoton

/-- Summing (s-l)(h-s) ≥ 0 over the positive tilted measure gives 'integral'.
    The moment ratio then bounds the span h/l of positive squared masses. -/
theorem mass_span {l h m₀ m₁ m₂ : ℝ} (hl : 0 ≤ l) (hh : 0 ≤ h) (h₀ : 0 ≤ m₀)
    (integral : m₂ + l*h*m₀ ≤ (l+h)*m₁) :
    4*l*h*m₀*m₂ ≤ (l+h)^2*m₁^2 := by
  have residual : 0 ≤ (l+h)*m₁ - (m₂ + l*h*m₀) := sub_nonneg.mpr integral
  have positive : 0 ≤ 4*l*h*m₀*((l+h)*m₁-(m₂+l*h*m₀)) :=
    mul_nonneg (by positivity) residual
  nlinarith [sq_nonneg ((l+h)*m₁-2*l*h*m₀)]

end OPH.TwoPhoton
