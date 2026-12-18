import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Significance of a pair of reversed trips. Gate truth tables, readings,
error model and their clock interpretation are separate. -/
namespace Loom.Answers

/-- A sequence of affirmative transmissions reads the conjunction. -/
theorem received (a b c d e : Bool) :
    (((((true && a) && b) && c) && d) && e) = true ↔
      a = true ∧ b = true ∧ c = true ∧ d = true ∧ e = true := by
  simp [and_assoc]

/-- The unknown endpoint phases cancel between crossings of one contact. -/
theorem reciprocal (p q x y w z : ℝ) :
    ((w*q+y)-(w*p+x))+((z*p+x)-(z*q+y))=(z-w)*(p-q) := by ring

theorem ordered {p q x y w z : ℝ} (later : w < z)
    (outward : w*p+x ≤ w*q+y) (back : z*q+y ≤ z*p+x) : q ≤ p := by
  by_contra! wrong
  have bad := mul_neg_of_pos_of_neg (sub_pos.mpr later) (sub_neg.mpr wrong)
  rw [← reciprocal p q x y w z] at bad
  linarith

theorem around {a b c d e f : ℝ} (ab : b ≤ a) (bc : c ≤ b) (cd : d ≤ c)
    (de : e ≤ d) (ef : f ≤ e) (fa : a ≤ f) :
    a=b ∧ b=c ∧ c=d ∧ d=e ∧ e=f ∧ f=a := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem simultaneous {p x y w z : ℝ}
    (outward : w*p+x ≤ w*p+y) (back : z*p+y ≤ z*p+x) :
    w*p+x=w*p+y ∧ z*p+x=z*p+y := by constructor <;> linarith

/-- Each observed time may depart by epsilon from its affine appointment. -/
theorem allowance {p q x y w z u v e : ℝ}
    (outward : u ≤ (w*q+y+e)-(w*p+x-e))
    (back : v ≤ (z*p+x+e)-(z*q+y-e)) :
    u+v ≤ (z-w)*(p-q)+4*e := by
  rw [← reciprocal p q x y w z]
  linarith

/-- For the six actual gaps. Sum the bounds after division by each gap. -/
theorem ringBudget {a b c d e f u v w x y z h : ℝ}
    (ab : u ≤ 12*(a-b)+4*h) (bc : v ≤ 11*(b-c)+4*h)
    (cd : w ≤ 10*(c-d)+4*h) (de : x ≤ 9*(d-e)+4*h)
    (ef : y ≤ 8*(e-f)+4*h) (fa : z ≤ 7*(f-a)+4*h) :
    u/12+v/11+w/10+x/9+y/8+z/7 ≤
      4*h*(1/12+1/11+1/10+1/9+1/8+1/7) := by linarith

/-- Translate a round-trip constraint on comoving distance into a
limit on a common radial scale, allowing any additional waiting. -/
theorem radius {D R chord x y z : ℝ} (angle : 0 < chord)
    (place : D=R*chord) (outward : D ≤ x-y) (back : D ≤ y-z) :
    R ≤ (x-z)/(2*chord) := by
  apply (le_div_iff₀ (by positivity : 0 < 2*chord)).mpr
  nlinarith

/-- q is the ratio of remaining optical range per active write.
The largest available fraction for the late trip from home 26 is
the maximum of t^3*(1-t), where t=q^3. -/
theorem envelope (t : ℝ) : t^3*(1-t) ≤ 27/256 := by
  have pos : 0 ≤ 16*t^2+8*t+3 := by nlinarith [sq_nonneg (4*t+1)]
  nlinarith [mul_nonneg (sq_nonneg (4*t-3)) pos]

assert_no_sorry received
assert_no_sorry reciprocal
assert_no_sorry ordered
assert_no_sorry around
assert_no_sorry simultaneous
assert_no_sorry allowance
assert_no_sorry ringBudget
assert_no_sorry radius
assert_no_sorry envelope
end Loom.Answers
