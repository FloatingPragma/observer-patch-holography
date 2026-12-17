import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.AxisLight

/-- Every other cyclic row is obtained by a polynomial in the same
operator. An inverse verified at one row transfers along this action. -/
theorem carry {V : Type} (p q f : V → V) (u : V)
    (inverse : q (p u) = u) (fp : ∀ x, p (f x) = f (p x))
    (fq : ∀ x, q (f x) = f (q x)) :
    q (p (f u)) = f u := by
  rw [fp,fq,inverse]

/-- Split a pulse into gradient g and circulating c. When the raw
reading is zero, the stable one equals minus the reconstructed curl. -/
theorem stable {V : Type} [AddCommGroup V] (k r : V → V)
    (read : V →+ V) (g c : V)
    (hk : k (g+c) = k c) (hc : r (k c) = c) (zero : read (g+c) = 0) :
    read g = -read (r (k (g+c))) := by
  rw [hk, hc]
  rw [map_add] at zero
  exact eq_neg_of_add_eq_zero_left zero

variable {R : Type} [CommRing R]

/-- Two probes in the calibrated plane and the field prediction
determine the determinant without recovering either planar component. -/
theorem volume (a b c d x y z : R) :
    a*(d*z-0*y)-b*(c*z-0*x)+0*(c*y-d*x)=(a*d-b*c)*z := by ring

/-- Exact difference between two proposed completions of a hidden pulse. -/
theorem reserve (h weight pulse blank rest : R) :
    -h*(rest+weight*pulse)-(-h*(rest+weight*blank)) =
      -h*weight*(pulse-blank) := by ring

assert_no_sorry carry
assert_no_sorry stable
assert_no_sorry volume
assert_no_sorry reserve

end ReciprocalSeamV4.AxisLight
