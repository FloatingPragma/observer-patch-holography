import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! The signs of the central contact and the delayed tag. Hypotheses are
unnormalized marginal equations. No access assumption on the active outcome. -/
namespace Crossing.Hinge

theorem active (s m w r : ℝ)
    (same : m = s^2)
    (postpone : 2*r = (1+s)*m+(1-s)*(-m))
    (joint : (1+w) = (1+r)) :
    w = s^3 := by
  rw [same] at postpone
  linarith

theorem unavailable (c s w : ℝ)
    (unit : c^2+s^2 = 1) (word : w=s^3) (pole : w=1 ∨ w= -1) :
    c=0 ∧ s^2=1 := by
  have a : (s^2-1)*(s^4+s^2+1)=0 := by
    have b : w^2=1 := by rcases pole with g | g <;> rw [g] <;> norm_num
    rw [word] at b
    linear_combination b
  have b : s^4+s^2+1 ≠ 0 := by nlinarith [sq_nonneg s, sq_nonneg (s^2)]
  have e := (mul_eq_zero.mp a).resolve_right b
  constructor
  · by_contra h
    nlinarith [sq_pos_of_ne_zero h]
  · linarith

theorem contact (w : ℝ) (selected : w=(4/5:ℝ)^3) :
    (1+w)/2=189/250 := by rw [selected]; norm_num

theorem missing_pair (s h z : ℝ) (same : 2*z=(1+h)*s+(1-h)*(-s)) :
    z=s*h := by linarith

#print axioms active
#print axioms unavailable
#print axioms contact
#print axioms missing_pair
end Crossing.Hinge
