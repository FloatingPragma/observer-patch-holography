import Mathlib
import Mathlib.Util.AssertNoSorry

/-!
# A chain of six returns

Inputs are the conditional optical inequalities and the printed, outward
rounded data bounds. No statement here identifies a delivered phase with
proper time or a signal bin with fastest travel.
-/

namespace UnisonRelay.Elapsed

open Finset

/-- For each edge t is the lower bound on the duration of the entire
return and d the one-way optical separation. A common upper lapse M
applies across these preparations. No shared clock offset occurs. -/
theorem peak_bound (d t : Fin 6 → ℝ) (M : ℝ)
    (rate : 0 ≤ M)
    (budget : ∀ i, (t i)^2 ≤ 4*M^2*(1-(d i)^2))
    (range : 1 ≤ ∑ i, d i)
    (scan : 239987/10000 ≤ ∑ i, (t i)^2) :
    10141/10000 < M := by
  have linear : ∀ i, (t i)^2 ≤ 4*M^2*(37/36 - (d i)/3) := by
    intro i
    apply (budget i).trans
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    nlinarith [sq_nonneg (d i - 1/6)]
  have upper := Finset.sum_le_sum (s := univ) (fun i _ => linear i)
  rw [← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_const,
    ← Finset.sum_div, card_univ, Fintype.card_fin, nsmul_eq_mul] at upper
  have step : (∑ i, (t i)^2) ≤ 4*M^2*(35/6) := by
    apply upper.trans
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    norm_num
    linarith
  by_contra! h
  have sq := mul_self_le_mul_self rate h
  nlinarith

/-- If the interior never runs faster, the two detector latencies
must differ. The sum and radar bounds are separate empirical premises. -/
theorem delay_bound (far near excess total : ℝ)
    (radar : 1 < far-near+excess)
    (triangle : far-near ≤ total)
    (chain : total ≤ 37274/1000000) :
    962726/1000000 < excess := by
  linarith

/-- Local Taylor certificate after all larger alternatives have been
removed. The two residual components include no measurement rounding. -/
theorem no_second_root (dx dy r D p q u v : ℝ)
    (small : r ≤ 1/5000) (det : 7/100 ≤ D)
    (dominates : |dx| ≤ r ∧ |dy| ≤ r)
    (residual : |p| ≤ 4*r^2 ∧ |q| ≤ 4*r^2)
    (coeff : |u| ≤ 3/2 ∧ |v| ≤ 3/2)
    (cramer : D*r ≤ |u*p|+|v*q|) :
    dx = 0 ∧ dy = 0 := by
  have hr : 0 ≤ r := (abs_nonneg dx).trans dominates.left
  rw [abs_mul, abs_mul] at cramer
  have a := mul_le_mul coeff.left residual.left (abs_nonneg p) (by norm_num)
  have b := mul_le_mul coeff.right residual.right (abs_nonneg q) (by norm_num)
  have h : r = 0 := by
    nlinarith [mul_le_mul_of_nonneg_right det hr, mul_le_mul_of_nonneg_right small hr]
  rw [h] at dominates
  exact ⟨abs_nonpos_iff.mp dominates.left,abs_nonpos_iff.mp dominates.right⟩

/-- At a larger radius the other leg takes at least one tenth of
the two wall periods. The caller can therefore use the observed
scan there. A smaller radius needs no extrapolation of the scan. -/
theorem two_returns (d e M : ℝ) (rate : 0 ≤ M)
    (radar : 1 < 2*d + e ∨ 1 < d + 2*e)
    (out : M ≤ 1060563/1000000 → 1/10 < d →
       (19997722/10000000 : ℝ)^2 ≤ 4*M^2*(1-d^2))
    (back : M ≤ 1060563/1000000 → 1/10 < e →
       (19999083/10000000 : ℝ)^2 ≤ 4*M^2*(1-e^2)) :
    1060563/1000000 < M := by
  by_contra! h
  have sq := mul_self_le_mul_self rate h
  have hd : d ≤ 333393/1000000 := by
    by_contra! h'
    have le := out h (by linarith)
    have ha : 0 ≤ 1 - d^2 := by
      by_contra! hl
      linarith [mul_nonpos_of_nonneg_of_nonpos (by positivity : 0 ≤ 4*M^2) hl.le]
    have b := mul_le_mul_of_nonneg_right sq ha
    nlinarith [mul_self_le_mul_self (by norm_num : (0:ℝ) ≤ 333393/1000000) h'.le]
  have he : e ≤ 333212/1000000 := by
    by_contra! h'
    have le := back h (by linarith)
    have ha : 0 ≤ 1 - e^2 := by
      by_contra! hl
      linarith [mul_nonpos_of_nonneg_of_nonpos (by positivity : 0 ≤ 4*M^2) hl.le]
    have b := mul_le_mul_of_nonneg_right sq ha
    nlinarith [mul_self_le_mul_self (by norm_num : (0:ℝ) ≤ 333212/1000000) h'.le]
  rcases radar with r | r <;> linarith

/-- Recovering the individual harmonics also needs the special
unitary condition. Only their difference enters interference. -/
theorem weights (m n : ℤ) (det : 3*m + 2*n = 0)
    (gap : m - n = 5) : m = 2 ∧ n = -3 := by
  omega

assert_no_sorry two_returns
assert_no_sorry weights
assert_no_sorry peak_bound
assert_no_sorry delay_bound
assert_no_sorry no_second_root

end UnisonRelay.Elapsed
