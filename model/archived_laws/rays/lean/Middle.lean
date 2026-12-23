import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Sqrt

/- Signs in *contact* order X,Y,Z. Every variable below is a probability
   or a mean of recorded products. The release order may be XZ then Y. -/
namespace Middle

/-- A,B,C,D are the four masses of (XY,YZ) in ++,+-,-+,-- order.
    Each possible value of XY has the same conditional YZ mean.
    Unnormalized identities allow zero-probability cells. -/
theorem product (A B C D a b : ℝ)
    (first : A + B - C - D = a)
    (plus : A - B = (A+B)*b) (minus : C - D = (C+D)*b) :
    A - B - C + D = a*b := by
  rw [← first]
  linear_combination plus - minus

/-- The two neighbor classes have opposite means and equal multiplicities. -/
theorem five (c : ℝ)
    (same : (1 + c + c - c - c)/5 = (c*c + c*c + c*c + c*c + c*c)/5) :
    5*c^2 = 1 := by
  linear_combination -5 * same

/-- After uniform insertion, one common attenuation at an adjacent and
    an equal pair suffices. The all-zero adjacent response is exceptional. -/
theorem uniform (c gain : ℝ) (nz : c ≠ 0)
    (adjacent : c/3 = gain*c) (diagonal : (1+5*c^2)/6 = gain) :
    gain = 1/3 ∧ 5*c^2 = 1 := by
  have g : gain = 1/3 := by
    apply mul_right_cancel₀ nz
    rw [← adjacent]
    ring
  exact ⟨g, by linarith⟩

theorem positive_root (c : ℝ) (pos : 0 < c) (h : 5*c^2 = 1) :
    c = 1 / Real.sqrt 5 := by
  have sq : (Real.sqrt 5)^2 = 5 := Real.sq_sqrt (by norm_num)
  have gt : 0 < Real.sqrt 5 := Real.sqrt_pos.2 (by norm_num)
  apply (eq_div_iff gt.ne').2
  have eq : (c * Real.sqrt 5)^2 = 1 := by rw [mul_pow,sq, mul_comm,h]
  nlinarith [mul_pos pos gt]

/-- Tight endpoint checks can miss a retained common random choice of
    transition. Its covariance remains visible at the second write. -/
theorem mixture (p x y : ℝ) (hp : 0 < p) (hq : p < 1) (diff : x ≠ y) :
    (p*x + (1-p)*y)^2 < p*x^2 + (1-p)*y^2 := by
  have t := mul_pos (mul_pos hp (sub_pos.mpr hq)) (sq_pos_of_ne_zero (sub_ne_zero.mpr diff))
  nlinarith only [t]

#print axioms product
#print axioms five
#print axioms uniform
#print axioms positive_root
#print axioms mixture

end Middle
