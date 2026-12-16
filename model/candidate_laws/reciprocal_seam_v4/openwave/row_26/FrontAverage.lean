import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparison of a normalized 16-contact shift P and shell volume S.
The two gains, common shell k = 1 − qᵤ qᵥ, timing calibration and the
interpretation of D and M as release and spatial mass are hypotheses. -/

namespace ReciprocalSeam.FrontAverage

noncomputable section

def P (A B : ℝ) : ℝ := (A + B) / 2
def S (k A B : ℝ) : ℝ := k*A + (1-k)*B
def D (r A B : ℝ) : ℝ := A + 2*(B-A)*r^2
def M (r A B : ℝ) : ℝ := B + (A-B)*r^2

variable {A B k r e : ℝ}

theorem contrast (k A B : ℝ) :
    2*(P A B - S k A B) = (1-2*k)*(A-B) := by
  unfold P S
  ring

theorem match_iff (hk : k < 1/2) : P A B = S k A B ↔ A = B := by
  constructor
  · intro h
    have ht := contrast k A B
    rw [h, sub_self, mul_zero] at ht
    exact sub_eq_zero.mp ((mul_eq_zero.mp ht.symm).resolve_left (by linarith))
  · intro h
    rw [h]
    unfold P S
    ring

theorem matched (hk : k < 1/2) (readings : P A B = S k A B) (r : ℝ) :
    D r A B = S k A B ∧ M r A B = S k A B := by
  rw [(match_iff hk).mp readings]
  unfold D M S
  constructor <;> ring

theorem null_shift (hk : k < 1/2) (hr : 0 < r) (edge : r < 1/2)
    (null : P A B = 0) (positive : 0 < S k A B) : D r A B < 0 := by
  have hn : A = -B := by unfold P at null; linarith
  have hgap : 0 < 1 - 2*k := by linarith
  have hb : 0 < B := by
    rw [hn] at positive
    unfold S at positive
    apply lt_of_not_ge
    intro h
    linarith only [positive, mul_nonpos_of_nonneg_of_nonpos hgap.le h]
  have hf : 4*r^2 - 1 < 0 := by
    nlinarith only [mul_pos (sub_pos.mpr edge) (add_pos hr (show (0:ℝ) < 1/2 by norm_num))]
  rw [hn]
  unfold D
  linarith only [mul_neg_of_pos_of_neg hb hf]

/-- The exact multiplier keeps the radius dependence of the uncertainty. -/
theorem residual (r k A B : ℝ) :
    (1-2*k)*(D r A B - S k A B) = (1-k-2*r^2)*(2*(P A B - S k A B)) := by
  unfold P D S
  ring

theorem stable (hk : 0 ≤ k) (upper : k < 1/2) (hr : 0 ≤ r) (edge : r ≤ 1/2)
    (near : |P A B - S k A B| ≤ e) :
    (1-2*k)*|D r A B - S k A B| ≤ 2*e := by
  have hr2 : r^2 ≤ 1/4 := by nlinarith [mul_self_le_mul_self hr edge]
  have hf : 0 ≤ 1-k-2*r^2 := by linarith
  have le : 1-k-2*r^2 ≤ 1 := by linarith [sq_nonneg r]
  have hgap : 0 ≤ 1-2*k := by linarith
  rw [← abs_of_nonneg hgap, ← abs_mul, residual, abs_mul, abs_of_nonneg hf,
      abs_mul, abs_of_pos (show (0:ℝ) < 2 by norm_num)]
  exact (mul_le_of_le_one_left (by positivity) le).trans
    (mul_le_mul_of_nonneg_left near (by norm_num))

/-- The same two weights must be used on both instruments. Equal bins
take w = 1/2. This recovers only averaged gains, not either bin alone. -/
theorem pooled {A₁ B₁ A₂ B₂ w : ℝ} (hk : k < 1/2)
    (readings : w*P A₁ B₁ + (1-w)*P A₂ B₂ =
      w*S k A₁ B₁ + (1-w)*S k A₂ B₂) :
    w*A₁ + (1-w)*A₂ = w*B₁ + (1-w)*B₂ := by
  apply (match_iff hk).mp
  unfold P S at readings ⊢
  linarith only [readings]

assert_no_sorry contrast
assert_no_sorry match_iff
assert_no_sorry matched
assert_no_sorry null_shift
assert_no_sorry residual
assert_no_sorry stable
assert_no_sorry pooled

end
end ReciprocalSeam.FrontAverage
