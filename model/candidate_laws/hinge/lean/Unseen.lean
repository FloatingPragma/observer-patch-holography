import Mathlib.Tactic

/-!
A sign is retained on a contact. An observer who cannot see the sign
compares a different, compatible counter before and after the contact.
This is a finite algebraic implication. No assumption about an actual
observer's access to the counter is hidden in the statement.
-/

set_option autoImplicit false
namespace Hinge.Unseen

/-- Two independent identities. The first comes from adding unnormalised
integer updates. The second is an operational no-drift test with unknown
positive-sign frequency p. -/
theorem unique_weight (a b x y z p : ℝ)
    (ha : 0 < a) (hb : 0 < b) (separates : y ≠ z)
    (counter : a*y + b*z = (a+b)*x)
    (unseen : p*y + (1-p)*z = x) :
    p = a/(a+b) := by
  apply (eq_div_iff (by positivity : a+b ≠ 0)).2
  apply mul_right_cancel₀ (sub_ne_zero.mpr separates)
  linear_combination (a+b) * unseen - counter

/-- A compatible comparison has the same summed counter under the two
signed branches. The cross terms have opposite signs. -/
theorem cancellation (d e t k a b x y z : ℝ)
    (plus : a = d + e*t) (minus : b = d - e*t)
    (yp : a*y = d*x + e*k) (zm : b*z = d*x - e*k) :
    a*y + b*z = (a+b)*x := by
  rw [yp, zm, plus, minus]
  ring

/-- The observed counter has to discriminate the branches. -/
theorem separates (d e t k a b x y z : ℝ)
    (hd : 0 < d) (he : 0 < e) (contrast : k ≠ t*x)
    (plus : a = d + e*t) (minus : b = d - e*t)
    (yp : a*y = d*x + e*k) (zm : b*z = d*x - e*k) :
    y ≠ z := by
  intro same
  subst z
  rw [plus] at yp
  rw [minus] at zm
  have h : y = x := by
    apply mul_left_cancel₀ hd.ne'
    linear_combination (yp + zm) / 2
  subst y
  apply contrast
  apply mul_left_cancel₀ he.ne'
  linear_combination -yp

/-- In the absence of a visible contrast the balance test is vacuous. -/
theorem blind (x p : ℝ) : p*x + (1-p)*x = x := by ring

#print axioms unique_weight
#print axioms cancellation
#print axioms separates
end Hinge.Unseen
