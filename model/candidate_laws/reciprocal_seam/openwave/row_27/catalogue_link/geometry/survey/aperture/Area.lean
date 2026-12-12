import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.CatalogueLink.Area
set_option autoImplicit false

theorem inverse (m n : ℝ) :
    let x := (-5*m+n)/171
    let y := (-14*m-n)/171
    (-9*(x+y),9*(14*x-5*y))=(m,n) := by
  dsimp
  apply Prod.ext <;> simp only <;> ring

theorem response (j k : ℝ) :
    (-5-20*j)*(-1+k) - (1-20*k)*(-14+j) = 19*(1+j-15*k) := by ring

theorem detChange (a b c t : ℝ) :
    (a+4*t/5)*(b-24*t/5) - (c-2*t)^2 - (a*b-c^2) =
      4*t/5*(b-6*a+5*c) - 196*t^2/25 := by ring

theorem shrink (a b c : ℝ) (ha : 3<a) (hb : b<15/2) (hd : 7<a+b-2*c) :
    b-6*a+5*c < -7/4 := by
  linarith

theorem gains (p q r s a b c : ℝ) :
    let x := p^2*a+2*p*q*c+q^2*b
    let y := r^2*a+2*r*s*c+s^2*b
    let z := p*r*a+(p*s+q*r)*c+q*s*b
    x*y-z^2=(p*s-q*r)^2*(a*b-c^2) := by dsimp; ring

assert_no_sorry inverse
assert_no_sorry response
assert_no_sorry detChange
assert_no_sorry shrink
assert_no_sorry gains
end ReciprocalSeam.CatalogueLink.Area

namespace ReciprocalSeam.CatalogueLink.Area

/-- A two-channel free record with a common retarded transfer from a
    single clock. This also covers any truncation of formal histories. -/
theorem singleReturn {R : Type} [CommRing R] (a b c d u v j k : R) :
    (a+u*j)*(d+v*k) - (b+u*k)*(c+v*j) =
    a*d-b*c+j*(u*d-b*v)+k*(a*v-c*u) := by ring

/-- A symmetric comparison eliminates the even quadratic term exactly. -/
theorem compare (a b c t : ℝ) :
    ((a+4*t/5)*(b-24*t/5) - (c-2*t)^2) -
    ((a-4*t/5)*(b+24*t/5) - (c+2*t)^2) =
    8*t/5*(b-6*a+5*c) := by ring

assert_no_sorry singleReturn
assert_no_sorry compare
end ReciprocalSeam.CatalogueLink.Area

namespace ReciprocalSeam.CatalogueLink.Area

theorem held (m n j : ℝ) :
    (-5*m+n-20*j)/171 + 20*((-14*m-n+j)/171) = -(15*m+n)/9 := by ring

assert_no_sorry held
end ReciprocalSeam.CatalogueLink.Area
