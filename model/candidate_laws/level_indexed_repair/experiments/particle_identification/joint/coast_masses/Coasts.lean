import Mathlib.Tactic

/-! Each positive stretch D is independently measured on a free collinear
coast in one inertial frame. For a particle of rest mass m, E+p=mD and
E-p=m/D. The premises below express conservation of both components for
an isolated encounter in which each of two massive participants keeps its
own mass. Door numbers and uncalibrated local credits supply neither premise. -/

namespace OPH.TwoCoasts

/-- If the faster incoming particle goes from a to c, a change of speed
requires ac=bd. This gives the fourth coast from the first three. -/
theorem unchanged_or_product {a b c d m n : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hm : 0 < m) (hn : 0 < n)
    (plus : m*a+n*b = m*c+n*d) (minus : m/a+n/b = m/c+n/d) :
    (a = c ∧ b = d) ∨ a*c = b*d := by
  have lin : m*(a-c) = n*(d-b) := by linarith only [plus]
  by_cases same : a = c
  · left
    refine ⟨same, ?_⟩
    rw [same, sub_self, mul_zero] at lin
    exact (sub_eq_zero.mp ((mul_eq_zero.mp lin.symm).resolve_left hn.ne')).symm
  · right
    field_simp [ha.ne', hb.ne', hc.ne', hd.ne'] at minus
    have quad : m*(a-c)*(b*d) = n*(d-b)*(a*c) := by
      linear_combination -minus
    rw [← lin] at quad
    exact (mul_left_cancel₀ (mul_ne_zero hm.ne' (sub_ne_zero.mpr same)) quad).symm

/-- Preserving fast/slow order in a positive-mass elastic encounter forces
both speeds to remain unchanged. A changed unordered pair fixes the assignment. -/
theorem order_preserved {a b c d m n : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hm : 0 < m) (hn : 0 < n) (faster : b < a) (slower : c < d)
    (plus : m*a+n*b = m*d+n*c) (minus : m/a+n/b = m/d+n/c) :
    a = d ∧ b = c := by
  apply (unchanged_or_product ha hb hd hc hm hn plus minus).resolve_right
  exact (lt_trans (mul_lt_mul_of_pos_right faster hc)
    (mul_lt_mul_of_pos_left slower ha)).ne'

/-- No label of the outgoing bodies is needed for the common-mass test. -/
theorem equal_masses {a b c d : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (plus : a+b = c+d) (minus : 1/a+1/b = 1/c+1/d) :
    (a = c ∧ b = d) ∨ (a = d ∧ b = c) := by
  field_simp [ha.ne', hb.ne', hc.ne', hd.ne'] at minus
  have mult : (a+b)*(c*d) = (c+d)*(a*b) := by linear_combination minus
  rw [← plus] at mult
  have same := mul_left_cancel₀ (add_pos ha hb).ne' mult
  have pair : (a-c)*(a-d) = 0 := by linear_combination a * plus + same
  rcases mul_eq_zero.mp pair with h|h
  · left
    constructor <;> linarith
  · right
    constructor <;> linarith

/-- The unique ratio for the nontrivial assignment. -/
theorem mass_ratio {a b c d m n : ℝ} (hn : 0 < n) (change : a ≠ c)
    (plus : m*a+n*b = m*c+n*d) : m/n = (d-b)/(a-c) := by
  apply (div_eq_div_iff hn.ne' (sub_ne_zero.mpr change)).mpr
  linear_combination plus

end OPH.TwoCoasts
