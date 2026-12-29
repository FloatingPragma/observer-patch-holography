import Mathlib.Tactic

/-! A measured outreach test for one common charge scale. The two restored
full turns identify equal additive readings. A one-cell exterior-code charge
is an integer between −3 and +3 in units of e/3 (ChargeScale.lean).
Interpreting each named response as one sharp product is a separate premise.
All bounds below concern differences on a fixed oriented calibration. -/

namespace OutreachScale

theorem exact_sum {z c n p k j : ℝ}
    (hz : 3*z = c+n+p) (hp : 3*p = z+k+j) :
    k+j = 8*z-3*(c+n) := by linarith

/-- Each term can be given its own uncertainty. The two turn discrepancies
are 3z−c−n−p and 3p−z−k−j in the calibrated additive units. -/
theorem error_budget {t z c n p k j ez ec en e₁ e₂ : ℝ}
    (hz : |z-t| ≤ ez) (hc : |c| ≤ ec) (hn : |n| ≤ en)
    (h₁ : |3*z-c-n-p| ≤ e₁) (h₂ : |3*p-z-k-j| ≤ e₂) :
    |k+j-8*t| ≤ 8*ez+3*ec+3*en+3*e₁+e₂ := by
  obtain ⟨hz₁,hz₂⟩ := abs_le.mp hz
  obtain ⟨hc₁,hc₂⟩ := abs_le.mp hc
  obtain ⟨hn₁,hn₂⟩ := abs_le.mp hn
  obtain ⟨ha,hb⟩ := abs_le.mp h₁
  obtain ⟨hd,he⟩ := abs_le.mp h₂
  apply abs_le.mpr
  constructor <;> linarith

theorem max_magnitude {t k j budget : ℝ} (h : |k+j-8*t| ≤ budget) :
    4*|t|-budget/2 ≤ max |k| |j| := by
  obtain ⟨ha,hb⟩ := abs_le.mp h
  have hk := le_max_left |k| |j|
  have hj := le_max_right |k| |j|
  by_cases ht : 0 ≤ t
  · rw [abs_of_nonneg ht]
    linarith [le_abs_self k, le_abs_self j]
  · rw [abs_of_neg (lt_of_not_ge ht)]
    linarith [neg_le_abs k, neg_le_abs j]

/-- If the two turns are exact and the three anchor deviations each have
absolute error at most δ, the coefficient is 14. -/
theorem exact_turn_budget {t z c n p k j δ : ℝ}
    (hz : |z-t| ≤ δ) (hc : |c| ≤ δ) (hn : |n| ≤ δ)
    (h₁ : 3*z = c+n+p) (h₂ : 3*p = z+k+j) :
    |k+j-8*t| ≤ 14*δ := by
  have a : |3*z-c-n-p| ≤ 0 := by rw [show 3*z-c-n-p=0 by linarith, abs_zero]
  have b : |3*p-z-k-j| ≤ 0 := by rw [show 3*p-z-k-j=0 by linarith, abs_zero]
  linarith [error_budget hz hc hn a b]

/-- If both restored-turn comparisons *also* have error δ, the coefficient
is 18. The reference t itself sets the unit. -/
theorem uncertain_turn_budget {t z c n p k j δ : ℝ}
    (hz : |z-t| ≤ δ) (hc : |c| ≤ δ) (hn : |n| ≤ δ)
    (h₁ : |3*z-c-n-p| ≤ δ) (h₂ : |3*p-z-k-j| ≤ δ) :
    |k+j-8*t| ≤ 18*δ := by
  linarith [error_budget hz hc hn h₁ h₂]

/-- These coefficients are sharp: choose z=t−δ, c=n=δ, and let both
turn discrepancies be η (zero for exact turns; δ for uncertain turns).
Equal k,j attain the max bound whenever their common value is nonnegative. -/
theorem sharp {t δ η : ℝ} (hδ : 0 ≤ δ) (hη : 0 ≤ η) :
    let z := t-δ
    let p := 3*z-2*δ-η
    let k := 4*t-7*δ-2*η
    |z-t|=δ ∧ |3*z-δ-δ-p|=η ∧ |3*p-z-k-k|=η ∧
    |k+k-8*t|=14*δ+4*η ∧
    (0 ≤ k → max |k| |k| = 4*t-(14*δ+4*η)/2) := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [show t-δ-t = -δ by ring, abs_neg, abs_of_nonneg hδ]
  · rw [show 3*(t-δ)-δ-δ-(3*(t-δ)-2*δ-η) = η by ring, abs_of_nonneg hη]
  · rw [show 3*(3*(t-δ)-2*δ-η)-(t-δ)-(4*t-7*δ-2*η)-(4*t-7*δ-2*η)=η by ring,
        abs_of_nonneg hη]
  · rw [show 4*t-7*δ-2*η+(4*t-7*δ-2*η)-8*t = -(14*δ+4*η) by ring,
        abs_neg, abs_of_nonneg (by positivity)]
  · intro hk
    rw [max_self, abs_of_nonneg hk]
    ring

/-- In units with T=1, any aggregate discrepancy strictly below 2 forces
one response above three times the T reading. -/
theorem robust_ratio {t k j budget : ℝ}
    (h : |k+j-8*t| ≤ budget) (tight : budget < 2*|t|) :
    3*|t| < max |k| |j| := by linarith [max_magnitude h]

/-- If the reference T has its own independent interval around the nominal
one-unit standard, compare the partners with the largest compatible T. With
exact turns this holds for δ<1/10; with turn errors also ≤δ, for δ<1/12. -/
theorem uncertain_reference {t k j budget δ : ℝ}
    (h : |k+j-8*(1:ℝ)| ≤ budget) (ht : |t-1| ≤ δ)
    (tight : budget+6*δ < 2) :
    3*|t| < max |k| |j| := by
  have ht' : |t| ≤ 1+δ := by
    obtain ⟨ha,hb⟩ := abs_le.mp ht
    apply abs_le.mpr
    constructor <;> linarith
  have hh := max_magnitude h
  rw [abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 1), mul_one] at hh
  linarith

/-- An independent cost/error allowance at the two outgoing stations adds
linearly to the budget already accumulated on the inlet and turns. -/
theorem readout_error {t k j k' j' budget ek ej : ℝ}
    (h : |k+j-8*t| ≤ budget) (hk : |k'-k| ≤ ek) (hj : |j'-j| ≤ ej) :
    |k'+j'-8*t| ≤ budget+ek+ej := by
  obtain ⟨ha,hb⟩ := abs_le.mp h
  obtain ⟨hc,hd⟩ := abs_le.mp hk
  obtain ⟨he,hf⟩ := abs_le.mp hj
  apply abs_le.mpr
  constructor <;> linarith

/-- Integer variables count thirds of e. With D=−T and M=−2T, the one-cell
bound on M fixes T=1 and the negative charges to −1/3 and −2/3 of e.
At least one of K and J then lies above the complete one-cell roster. -/
theorem one_cell_consequence {t d m k j : ℤ} (ht : 0<t) (hd : d = -t)
    (hm : m = -2*t) (m_cell : -3 ≤ m) (hsum : k+j = 8*t) :
    t=1 ∧ d= -1 ∧ m= -2 ∧ (4 ≤ k ∨ 4 ≤ j) := by omega

/-- Conversely a −e identification at D assigns −2e at M and at least
+4e to one of K and J on the same additive scale. -/
theorem electron_scale {t d m k j : ℤ} (hd : d = -t) (electron : d = -3)
    (hm : m = -2*t) (hsum : k+j = 8*t) :
    t=3 ∧ m= -6 ∧ (12 ≤ k ∨ 12 ≤ j) := by omega

/-- No integrality of the two partners is needed to exclude a simultaneous
one-cell assignment: a nonzero T in thirds already has magnitude ≥1. -/
theorem obstruction {t k j budget : ℝ} (unit : 1 ≤ |t|) (h : |k+j-8*t| ≤ budget)
    (tight : budget < 2*|t|) : ¬ (|k| ≤ 3 ∧ |j| ≤ 3) := by
  rintro ⟨hk,hj⟩
  have hmax := max_le hk hj
  linarith [robust_ratio h tight]

end OutreachScale
