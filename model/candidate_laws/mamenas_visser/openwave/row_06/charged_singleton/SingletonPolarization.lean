import Mathlib

namespace OPH.MamenasVisser.SingletonPolarization

/-- Distinguishable sector orders are measured separately after the sharp
SWAP: each sign and chosen order has one fourth of the incident weight. -/
theorem mixed_agreement (p : ℝ) :
    p/4+p/4=p/2 ∧ p/4+p/4+p/4+p/4=p := by constructor <;> ring

theorem charged_average (a b : ℝ) :
    (a+b)/4+(a+b)/4+(a+b)/2=a+b := by ring

theorem dark_amplitude_loss (a b : ℝ) :
    2*((a+b)/2)^2+(a-b)^2/2=a^2+b^2 := by ring

/-- The common second-turn analyzer follows the prepared reference ray.
Each of the two unlike-orbital orderings has one fourth of its initial weight. -/
theorem measured_records (x : ℝ) :
    x+4*((1-x)/4)=1 ∧ (1-x)/4+(1-x)/4=(1-x)/2 := by constructor <;> ring

theorem zero_helicity_of_real_preparation (p : ℝ) :
    (1-p)/2 - (1-p)/2 = 0 := by ring

end OPH.MamenasVisser.SingletonPolarization
