import Mathlib.Tactic

namespace OPH.MamenasVisser.IndependentBanks

/-- The signed deficit from two like-stock comparisons and a cross comparison. -/
def contrastSq (pAA pBB pAB : ℝ) : ℝ := 2 * (2 * pAB - pAA - pBB)

theorem identical_stocks (p : ℝ) : contrastSq p p p = 0 := by
  simp [contrastSq]
  ring

/-- Each emitted binary mark is read and re-prepared independently before booking. -/
theorem pooled_tags (h : ℝ) : contrastSq (h*(1-h)) 0 (h/2) = 2*h^2 := by
  unfold contrastSq
  ring

theorem split_cold (x : ℝ) :
    contrastSq (x*(1-x)) 0 (1/2) = 1+x^2+(1-x)^2 := by
  unfold contrastSq
  ring

/-- Subtract the two-service joined energy census from the matched split census. -/
theorem pulse_difference (x split joined : ℝ) :
    2*((-x)*split+split) - (2*(-x)*joined) = 2*((1-x)*split+x*joined) := by ring

end OPH.MamenasVisser.IndependentBanks
