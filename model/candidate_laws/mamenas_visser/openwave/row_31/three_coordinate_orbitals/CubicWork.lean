import Mathlib.Tactic

namespace CubicWork

/-- Separately calibrated clock levels give a two-sided transition error budget. -/
theorem transition_bounds {g e g' e' δ : ℝ}
    (hg : |g' - g| ≤ δ) (he : |e' - e| ≤ δ) :
    e - g - 2 * δ ≤ e' - g' ∧ e' - g' ≤ e - g + 2 * δ := by
  rw [abs_le] at hg he
  constructor <;> linarith [hg.1, hg.2, he.1, he.2]

/-- Propagate two transition intervals into a ratio, keeping the original measured zero. -/
theorem transition_ratio {a b a' b' ε : ℝ} (ha : 0 ≤ a - ε) (hb : 0 < b - ε)
    (aa : a - ε ≤ a') (ab : a' ≤ a + ε) (ba : b - ε ≤ b') (bb : b' ≤ b + ε) :
    (a - ε) / (b + ε) ≤ a' / b' ∧ a' / b' ≤ (a + ε) / (b - ε) := by
  have hb' : 0 < b' := lt_of_lt_of_le hb ba
  have hap : 0 ≤ a' := le_trans ha aa
  constructor
  · calc
      (a - ε) / (b + ε) ≤ (a - ε) / b' := div_le_div_of_nonneg_left ha hb' bb
      _ ≤ a' / b' := div_le_div_of_nonneg_right aa hb'.le
  · calc
      a' / b' ≤ a' / (b - ε) := div_le_div_of_nonneg_left hap hb ba
      _ ≤ (a + ε) / (b - ε) := div_le_div_of_nonneg_right ab hb.le

end CubicWork
