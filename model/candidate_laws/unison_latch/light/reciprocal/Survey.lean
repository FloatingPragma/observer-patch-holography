import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
# From a clock survey to an area comparison

The two weights, proper-volume matching, static optical geometry, clock
comparisons at matched sites and the meaning of the entropy are physical
hypotheses. These implications concern a single observer and one tangent.
-/

namespace UnisonLatch.Survey

def clockContrast (a b rim bulk : ℝ) : ℝ := a * rim - b * bulk

/-- Bound the discrepancy with stationarity using errors of two clock
averages and a separate allowance for the geometric interpretation. -/
theorem residual {η a b S A u v x y ε δ γ : ℝ}
    (gain : 0 ≤ η) (wa : 0 ≤ a) (wb : 0 ≤ b)
    (geometry : |A - clockContrast a b u v| ≤ γ)
    (rim : |u - x| ≤ ε) (bulk : |v - y| ≤ δ) :
    |(S + η * A) - (S + η * clockContrast a b x y)| ≤ η * (γ + a*ε + b*δ) := by
  unfold clockContrast at *
  rcases abs_le.mp geometry with ⟨ga, gb⟩
  rcases abs_le.mp rim with ⟨ra, rb⟩
  rcases abs_le.mp bulk with ⟨va, vb⟩
  have hi : A - (a*x - b*y) ≤ γ + a*ε + b*δ := by
    linarith [mul_le_mul_of_nonneg_left rb wa, mul_le_mul_of_nonneg_left va wb]
  have lo : -(γ + a*ε + b*δ) ≤ A - (a*x - b*y) := by
    linarith [mul_le_mul_of_nonneg_left ra wa, mul_le_mul_of_nonneg_left vb wb]
  apply abs_le.mpr
  constructor <;> linarith [mul_le_mul_of_nonneg_left hi gain, mul_le_mul_of_nonneg_left lo gain]

/-- Eliminate the common calibration in a prediction for another change
of opening. This does not provide the first calibration or the survey. -/
theorem comparison {η s t a b : ℝ}
    (first : s + η * a = 0) (second : t + η * b = 0) :
    s * b = t * a := by
  linarith [congrArg (fun z => z * b) first, congrArg (fun z => z * a) second]

/-- A single physical area slope cannot serve two different proposed
entropy slopes with small errors on both claims. -/
theorem discrepancy {s t u ε δ : ℝ}
    (first : |s + u| ≤ ε) (second : |t + u| ≤ δ) :
    |s - t| ≤ ε + δ := by
  rcases abs_le.mp first with ⟨sa,sb⟩
  rcases abs_le.mp second with ⟨ta,tb⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

assert_no_sorry residual
assert_no_sorry comparison
assert_no_sorry discrepancy

end UnisonLatch.Survey
