import Mathlib.Tactic

/-! Differences are door-0 minus door-1 arrival times, with any difference
of release, transport and detector delays removed in one calibrated time.
The two periods may be different. -/
namespace OPH.UniformMarks

theorem mark_differences {d₁ d₃ d₄ p q : ℝ}
    (third : d₃ = d₁ + 2*(p-q)) (fourth : d₄ = d₁ + 3*(p-q)) :
    d₁ = 3*d₃-2*d₄ := by linarith

/-- Each of the three *difference* measurements can deviate by at most e
from a uniform-period fit. A and B bound the calibrated third and fourth
order reversals; δ bounds the first-mark offset. -/
theorem timing_budget {d₁ d₃ d₄ m₁ m₃ m₄ p q e A B δ : ℝ}
    (third : m₃ = m₁ + 2*(p-q)) (fourth : m₄ = m₁ + 3*(p-q))
    (early : -δ ≤ d₁) (lead : d₃ ≤ -A) (late : B ≤ d₄)
    (firstFit : |d₁-m₁| ≤ e) (thirdFit : |d₃-m₃| ≤ e)
    (fourthFit : |d₄-m₄| ≤ e) : 3*A+2*B-δ ≤ 6*e := by
  have a := abs_le.mp firstFit
  have b := abs_le.mp thirdFit
  have c := abs_le.mp fourthFit
  linarith [mark_differences third fourth, a.2, b.1, c.2]

end OPH.UniformMarks
