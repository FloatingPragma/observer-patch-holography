import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamFold

/-- Real and imaginary components of f minus/plus i q g. -/
theorem massShell (x y a b q : ℝ) (hq : q ≠ 0) :
    ((x+q*b)^2+(y-q*a)^2+(x-q*b)^2+(y+q*a)^2)/(2*q)
     = (x^2+y^2)/q + q*(a^2+b^2) := by
  field_simp
  ring

theorem inverse (x y a b q : ℝ) (hq : q ≠ 0) :
    ((x+q*b)+(x-q*b))/2=x ∧ ((y-q*a)+(y+q*a))/2=y ∧
    ((y+q*a)-(y-q*a))/(2*q)=a ∧ ((x+q*b)-(x-q*b))/(2*q)=b := by
  refine ⟨?_,?_,?_,?_⟩ <;> field_simp <;> ring

/-- z/L is the conformal rescaling. With s = ±1 the product rule gives
the normal, respectively temporal, derivative terms. The common L^3
factor has been cleared, and w denotes the flat wave operator on u. -/
theorem conformal (u du w z s : ℝ) :
    z^2*(z*w+2*s*du)-2*s*z*(u+z*du)+2*s*(z*u)=z^3*w := by ring

theorem signs (x y : ℝ) :
    ((x+y)+(x-y))/2=x ∧ ((x+y)-(x-y))/2=y := by
  constructor <;> ring

/-- A resolved positive difference for a symmetric, decreasing pulse
places the arrival past the midpoint. The monotonicity condition is
only needed on this pair. -/
theorem order (x y u v e t T : ℝ)
    (hx : u ≤ x+e) (hy : y-e ≤ v) (h : x+2*e<y)
    (pulse : T ≤ t → v ≤ u) : t < T := by
  by_contra! hT
  linarith [pulse hT]

assert_no_sorry massShell
assert_no_sorry inverse
assert_no_sorry conformal
assert_no_sorry signs
assert_no_sorry order

end ReciprocalSeamV4.SeamFold
