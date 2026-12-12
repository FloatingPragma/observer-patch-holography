import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Rigid reconstruction from five signed turns. Work in reciprocal
radial coordinates. No physical angle or radial scale is supplied. -/
namespace ReciprocalSeam.Turn
set_option autoImplicit false

/-- A single projectivity taking consecutive labels to one another
gives a common sum at opposite indices. The centre is at infinity,
with image p and preimage -r. -/
theorem opposite {p r q b c : ℝ} (diff : p+r ≠ 0)
    (forward : b*(p+r)=p*p+q) (back : (-r)*(c+r)=p*c+q) :
    b+c=p-r := by
  apply mul_right_cancel₀ diff
  linarith

/-- For signed inverse half-turns ±t and ±u the common sum forces
the offset B to vanish. H is the common sum minus B. -/
theorem offset {K B x y H : ℝ} (k : K ≠ 0) (diff : x^2 ≠ y^2)
    (first : H*(B^2-x^2)=K*B) (second : H*(B^2-y^2)=K*B) :
    B=0 := by
  have h : H=0 := by
    apply mul_right_cancel₀ (sub_ne_zero.mpr diff)
    linarith
  apply mul_left_cancel₀ k
  subst H
  linarith

/-- B=0 fixes r=p. Eliminate the remaining matrix entry q. -/
theorem third {p b c q : ℝ} (second : b*(p+p)=p*p+q)
    (third : c*(b+p)=p*b+q) : c*(p+b)=p*(3*b-p) := by
  linarith

/-- Rescale all three reciprocals by the same
2 t (t²+1)(t²+3) / A. Here J=K/A² and t>1. -/
theorem sign {t J : ℝ} (ht : 1<t) (hj : J ≠ 0)
    (a b c : ℝ)
    (ha : a=(t^2+J)*(t^2+1)*(t^2+3))
    (hb : 2*b=((t^2+1)^2+4*J*t^2)*(t^2+3))
    (hc : c=(t^2*(t^2+3)^2+J*(3*t^2+1)^2)*(t^2+1)/(3*t^2+1))
    (relation : c*(a+b)=a*(3*b-a)) : J=1 := by
  have den : 0<3*t^2+1 := by nlinarith [sq_nonneg t]
  have he := (eq_div_iff den.ne').mp hc
  have m : 1<t^2 := by nlinarith
  have pos : 0 < 8*(t^2-1)^2*(t^2+1)*(t^2+3)*(3*t^2+1) := by
    have hp : 0 < t^2 - 1 := by linarith
    exact mul_pos (mul_pos (mul_pos (mul_pos (by norm_num) (pow_pos hp 2))
      (by linarith)) (by linarith)) den
  subst a
  have v := congrArg (fun z => z*(3*t^2+1)*2) relation
  have z : J*(J-1)*(8*(t^2-1)^2*(t^2+1)*(t^2+3)*(3*t^2+1)) = 0 := by
    linear_combination v - (2*b + 2*((t^2+J)*(t^2+1)*(t^2+3))) * he -
      ((t^2*(t^2+3)^2+J*(3*t^2+1)^2)*(t^2+1) -
        3*(t^2+J)*(t^2+1)*(t^2+3)*(3*t^2+1)) * hb
  exact sub_eq_zero.mp ((mul_eq_zero.mp ((mul_eq_zero.mp z).resolve_right
    pos.ne')).resolve_left hj)

assert_no_sorry opposite
assert_no_sorry offset
assert_no_sorry third
assert_no_sorry sign
end ReciprocalSeam.Turn
