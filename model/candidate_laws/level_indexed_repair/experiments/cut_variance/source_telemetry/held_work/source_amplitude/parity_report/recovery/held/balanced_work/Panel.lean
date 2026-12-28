import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.BalancedWork

/-- On a three-by-three count table with fixed marginals, differences on the
four corners determine the other cells. -/
theorem fixed_marginal_cells {a b c d e f g h i : ℝ}
    (r0 : a+b+c=0) (r1 : d+e+f=0) (r2 : g+h+i=0)
    (c0 : a+d+g=0) (c1 : b+e+h=0) (_c2 : c+f+i=0) :
    b= -(a+c) ∧ d= -(a+g) ∧ f= -(c+i) ∧ h= -(g+i) ∧ e=a+c+g+i := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- The equal-parity task counts all four even-even corners plus the odd-odd
middle cell. Its difference and three corner differences recover the fourth. -/
theorem fourth_corner {a c e g i work : ℝ} (center : e=a+c+g+i)
    (paid : work=a+c+e+g+i) : i=work/2-a-c-g := by linarith

/-- A bounded task with fixed mean on either parity cannot discriminate two
exposures more strongly than the registered true-order task. -/
theorem bounded_task {u v a b : ℝ} (huv : v ≤ u)
    (ha : 0 ≤ a ∧ a ≤ 1) (hb : 0 ≤ b ∧ b ≤ 1) :
    |((1+u)/2*a+(1-u)/2*b) - ((1+v)/2*a+(1-v)/2*b)| ≤ (u-v)/2 := by
  have h : ((1+u)/2*a+(1-u)/2*b) - ((1+v)/2*a+(1-v)/2*b) = (u-v)/2*(a-b) := by ring
  rw [h, abs_mul, abs_of_nonneg (by linarith : 0 ≤ (u-v)/2)]
  calc (u-v)/2 * |a-b| ≤ (u-v)/2 * 1 :=
         mul_le_mul_of_nonneg_left (abs_le.mpr ⟨by linarith [ha.1, hb.2], by linarith [ha.2,hb.1]⟩)
           (by linarith)
       _ = _ := mul_one _

/-- Clipping an inherited clock stamp commutes with taking the newer of
two stamps. This makes equality above a floor invariant under message merges. -/
theorem clipped_merge (floor a b : Nat) :
    max floor (max a b) = max (max floor a) (max floor b) := by omega

end OPH.BalancedWork
