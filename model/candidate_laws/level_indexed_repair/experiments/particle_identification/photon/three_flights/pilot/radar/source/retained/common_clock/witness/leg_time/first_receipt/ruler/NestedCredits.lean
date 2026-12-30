import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.NestedCredits

/-- The six endpoints are receipts at F and R. Each of three shared
payments leaves after the sending-side landmark and arrives by the
receiving-side landmark. A lower bound d on transit gives the premises.
Each station chooses its own nominal interval and allowed deviation. -/
theorem clockVariation {f₀ f₁ f₂ r₀ r₁ r₂ d f r εF εR : ℝ}
    (first : f₀ + d < r₀) (reply : r₁ + d < f₁) (last : f₂ + d < r₂)
    (fOne : f₁ - f₀ ≤ f + εF) (fTwo : 2 * (f - εF) ≤ f₂ - f₁)
    (rOne : r - εR ≤ r₁ - r₀) (rTwo : r₂ - r₁ ≤ 2 * (r + εR)) :
    3 * d < 2 * (εF + εR) := by
  linarith

/-- Constant periods conflict even when the clocks have unrelated rates,
the dates never repeat, and flight durations have only a zero floor. -/
theorem noAffinePair {f₀ f₁ f₂ r₀ r₁ r₂ f r : ℝ}
    (first : f₀ < r₀) (reply : r₁ < f₁) (last : f₂ < r₂)
    (fOne : f₁ - f₀ = f) (fTwo : f₂ - f₁ = 2 * f)
    (rOne : r₁ - r₀ = r) (rTwo : r₂ - r₁ = 2 * r) : False := by
  linarith

/-- Both 1950 spans contain the same 88 reference gaps and fit inside the
same 92. If the four edge gaps total at most 8/121 of the interior, the
extra replies cannot give the 129/121 ratio of the raw half-weight rule. -/
theorem referenceLoad {inside edges dense sparse : ℝ}
    (lower : inside < sparse) (upper : dense < inside + edges)
    (edgeBound : 121 * edges ≤ 8 * inside) : 121 * dense < 129 * sparse := by
  linarith

end OPH.NestedCredits
