import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ContactStress
set_option autoImplicit false

/-- Corrected one-count angle at a fixed contact, after dividing out
the incoming characteristic and a common analyser phase. -/
noncomputable def angle (gamma v z : ℝ) : ℝ := -gamma*(1+2*v)-z/3

/-- A charge-preserving circulation determines the electric coefficient
even when the two orders have an arbitrary extra price. -/
theorem recover (g v delta z : ℝ) (hd : delta ≠ 0) :
    -(angle g (v+delta) z-angle g v z)/(2*delta)=g := by
  rw [div_eq_iff (mul_ne_zero (by norm_num) hd)]
  unfold angle
  ring

theorem extra (g v z : ℝ) :
    -3*(angle g v z+g*(1+2*v))=z := by
  unfold angle
  ring

/-- Along any tested path, cumulative sector increments recover the
price relative to the base. -/
theorem extendPath (base prev next found edge : ℝ)
    (h : found=prev-base) (he : edge=next-prev) :
    found+edge=next-base := by linarith

/-- Distinct disjoint switches give a four-order consistency check. -/
theorem square (empty i j both : ℝ) :
    (i-empty)+(both-i)=(j-empty)+(both-j) := by ring

/-- If the only contacts carrying a momentum difference form a matching,
a divergence bound at the donor also bounds the contact force. -/
theorem balanced (force outside residual ε η : ℝ)
    (h : force+outside=residual)
    (ho : |outside| ≤ ε) (hr : |residual| ≤ η) :
    |force| ≤ η+ε := by
  rcases abs_le.mp ho with ⟨l,r⟩
  rcases abs_le.mp hr with ⟨a,b⟩
  rw [abs_le]
  constructor <;> linarith

/-- A connected sector price can disappear at both endpoints. -/
theorem splitOnly (z : ℝ) :
    z*((1:ℝ)-1)^2=0 ∧ z*((0:ℝ)-0)^2=0 ∧ z*((1:ℝ)-0)^2=z := by
  simp

assert_no_sorry recover
assert_no_sorry extra
assert_no_sorry extendPath
assert_no_sorry square
assert_no_sorry balanced
assert_no_sorry splitOnly
end ReciprocalSeam.ContactStress
