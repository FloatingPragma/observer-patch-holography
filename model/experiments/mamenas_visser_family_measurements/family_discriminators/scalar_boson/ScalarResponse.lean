import Mathlib.Tactic

/-! Finite implications for an operational scalar-response comparison.
Probabilities and response expectations in these lemmas refer to public records. -/
namespace ScalarResponse

/-- If two preparations book histories with the same law and produce the
same conditional signed response, their observed mean response is the same. -/
theorem matched_record_law {ι : Type*} [Fintype ι]
    (p q f g : ι → ℝ) (hp : ∀ i, p i = q i) (hf : ∀ i, f i = g i) :
    ∑ i, p i * f i = ∑ i, q i * g i := by
  rw [funext hp, funext hf]

/-- Referencing a line to a separately measured hand cancels common gain. -/
theorem common_hand_cancel (x y k : ℝ) (hk : k ≠ 0) :
    (k * x) / (k * y) = x / y := by
  rw [mul_div_mul_left _ _ hk]

/-- Scaling a supplied radial amplitude rescales its mass-squared form. -/
theorem radial_form (c v k : ℝ) : c * (k * v)^2 = k^2 * (c * v^2) := by
  ring

/-- The conditional expectations of four signed readouts of a single
product component satisfy the CHSH upper bound. -/
theorem product_chsh (a b c d : ℝ)
    (ha : -1 ≤ a ∧ a ≤ 1) (hb : -1 ≤ b ∧ b ≤ 1)
    (hc : -1 ≤ c ∧ c ≤ 1) (hd : -1 ≤ d ∧ d ≤ 1) :
    a * (c + d) + b * (c - d) ≤ 2 := by
  rcases le_total 0 (c + d) with hplus | hplus <;>
    rcases le_total 0 (c - d) with hminus | hminus
  · have hp := mul_le_mul_of_nonneg_right ha.2 hplus
    have hm := mul_le_mul_of_nonneg_right hb.2 hminus
    linarith [hc.2]
  · have hp := mul_le_mul_of_nonneg_right ha.2 hplus
    have hm := mul_le_mul_of_nonpos_right hb.1 hminus
    linarith [hd.2]
  · have hp := mul_le_mul_of_nonpos_right ha.1 hplus
    have hm := mul_le_mul_of_nonneg_right hb.2 hminus
    linarith [hd.1]
  · have hp := mul_le_mul_of_nonpos_right ha.1 hplus
    have hm := mul_le_mul_of_nonpos_right hb.1 hminus
    linarith [hc.1]

/-- Applies to a separable finite mixture when the source is heralded
before the analyzer choices and the same mixture is used by all four. -/
theorem separable_chsh {ι : Type*} [Fintype ι] (p score : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (ht : ∑ i, p i = 1) (hs : ∀ i, score i ≤ 2) :
    ∑ i, p i * score i ≤ 2 := by
  calc
    _ ≤ ∑ i, p i * 2 := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hs i) (hp i)
    _ = 2 := by rw [← Finset.sum_mul, ht, one_mul]

end ScalarResponse

