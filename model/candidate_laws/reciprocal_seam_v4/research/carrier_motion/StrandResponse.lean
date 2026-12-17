import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! ABCDE. Two paths that differ only in the order of the two colours. -/
namespace ReciprocalSeamV4.StrandResponse

/-- N=x+i y and M=u+i v interfere with factors 1 and -i.
    The other histories contribute the same K at both settings. -/
theorem two_paths (K J x y u v : ℝ) :
    (K + J*((x+u)^2 + (y+v)^2)) -
    (K + J*((x+v)^2 + (y-u)^2)) =
    J * (2*(x*u+y*v-x*v+y*u)) := by ring

/-- When A's intermediate occupancy is copied to an orthogonal
    record, the two paths instead contribute separate squares. -/
theorem marked (K J x y u v : ℝ) :
    K + J*(x^2+y^2+u^2+v^2) =
    K + J*(x^2+y^2+v^2+(-u)^2) := by ring

/-- A pair of sharp preparations suffices if an equal-colour pair
    gives the even response and the distinguished order gives the mean. -/
theorem double (even odd equal distinct : ℝ)
    (sym : equal = even) (blind : 2*distinct = even+odd) :
    2*(equal-distinct) = even-odd := by linarith

/-- The first arrival at E is a different outcome from the joint
    crossing. The intermediate CD transfer probability cancels. -/
theorem remote (n a c t f diff J : ℝ)
    (ha : a ≠ 0) (hf : f ≠ 0) (hj : J=n*a*c)
    (contrast : diff = J*f) :
    diff / f = J ∧ (diff/f)*t/a = n*c*t := by
  have h : diff/f = J := (div_eq_iff hf).2 contrast
  exact ⟨h, (div_eq_iff ha).2 (by rw [h,hj]; ring)⟩

/-- Every pair of positions has opposite changes of the two size
    coordinates when the assignments entirely trade sites. -/
theorem heights (h k : ℝ) : (h-k)+(k-h)=0 := by ring

assert_no_sorry two_paths
assert_no_sorry marked
assert_no_sorry double
assert_no_sorry remote
assert_no_sorry heights

end ReciprocalSeamV4.StrandResponse
