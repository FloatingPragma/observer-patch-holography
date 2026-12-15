import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the supplied triple probability and interface
rules. No geometric identification of the log dimensions is assumed.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/NestedScreen.lean -/

namespace ReciprocalSeam.NestedScreen
open Real

noncomputable def edge (q r : ℝ) : ℝ := q * log 10 + r * log 8

/-- The octet probability r is split equally across two logical labels. -/
noncomputable def logical (p q r : ℝ) : ℝ :=
  -(p * log p + q * log q + r * log r) + r * log 2

private theorem gap : log (32/5) = 2 * log 8 - log 10 := by
  rw [show (32:ℝ)/5 = 8*8/10 by norm_num, log_div (by norm_num) (by norm_num),
    log_mul (by norm_num) (by norm_num)]
  ring

/-- dp,dq,dr and c can be finite differences or derivatives. Only
the sum of the three swap changes needs to vanish for this conclusion. -/
theorem infer {dp dq dr c : ℝ} (total : dp + dq + dr = 0)
    (swaps : 3*(dq-dp) = 0) (cycle : c = dp+dq-dr/2) :
    dp = c/3 ∧ dq = c/3 ∧ dr = -2*c/3 ∧ edge dq dr = -log (32/5)*c/3 := by
  have hp : dp = c/3 := by linarith
  have hq : dq = c/3 := by linarith
  have hr : dr = -2*c/3 := by linarith
  refine ⟨hp, hq, hr, ?_⟩
  rw [edge, hq, hr, gap]
  ring

theorem edge_change (q r dq dr : ℝ) :
    edge (q+dq) (r+dr) - edge q r = edge dq dr := by
  unfold edge
  ring

/-- At the uniform 27-label reference the logical slope is the
opposite of the edge slope for any normalized affine variation. -/
theorem slope {dp dq dr : ℝ} (total : dp + dq + dr = 0) :
    HasDerivAt (fun t : ℝ => logical (1/27 + t*dp) (10/27 + t*dq)
      (16/27 + t*dr)) (-edge dq dr) 0 := by
  have x := hasDerivAt_id' (0 : ℝ)
  have p := (x.mul_const dp).const_add (1/27)
  have q := (x.mul_const dq).const_add (10/27)
  have r := (x.mul_const dr).const_add (16/27)
  have a := p.mul (p.log (by norm_num))
  have b := q.mul (q.log (by norm_num))
  have d := r.mul (r.log (by norm_num))
  unfold logical
  convert ((a.add b).add d).neg.add (r.mul_const (log 2)) using 1
  simp only [zero_mul, add_zero, one_mul]
  rw [edge, show (10:ℝ)/27 = 10*(1/27) by norm_num,
    show (16:ℝ)/27 = 2*(8*(1/27)) by norm_num,
    log_mul (by norm_num : (10:ℝ) ≠ 0) (by norm_num),
    log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num),
    log_mul (by norm_num : (8:ℝ) ≠ 0) (by norm_num),
    show dp = -dq-dr by linarith]
  ring

theorem fixed_pairs {dp dq dr c : ℝ} (total : dp + dq + dr = 0)
    (swaps : 3*(dq-dp) = 0) (cycle : c = dp+dq-dr/2) :
    HasDerivAt (fun t : ℝ => logical (1/27 + t*dp) (10/27 + t*dq)
      (16/27 + t*dr)) (log (32/5)*c/3) 0 := by
  have h := slope total
  rw [(infer total swaps cycle).2.2.2, neg_mul, neg_div, neg_neg] at h
  exact h

/-- Additive pairwise interfaces count each internal face twice
in single areas and remove it twice in the corresponding union. -/
theorem pair_interfaces {a b c ab bc ca u v w area : ℝ}
    (left : ab = a+b-2*u) (right : bc = b+c-2*v) (back : ca = c+a-2*w)
    (triple : area = a+b+c-2*(u+v+w)) :
    area = (ab+bc+ca) - (a+b+c) := by
  rw [left, right, back, triple]
  ring

/-- If triple area changes are pair sums minus single sums, no
multiple of this area can cancel a nonzero fixed-pair logical slope. -/
theorem interface_obstruction {pairs singles area c : ℝ}
    (rule : area = pairs - singles) (hp : pairs = 0) (hs : singles = 0)
    (changed : c ≠ 0) (η : ℝ) : log (32/5)*c/3 + η*area ≠ 0 := by
  rw [rule, hp, hs, sub_zero, mul_zero, add_zero]
  exact div_ne_zero (mul_ne_zero (log_pos (by norm_num)).ne' changed) (by norm_num)

assert_no_sorry infer
assert_no_sorry edge_change
assert_no_sorry slope
assert_no_sorry fixed_pairs
assert_no_sorry pair_interfaces
assert_no_sorry interface_obstruction

end ReciprocalSeam.NestedScreen
