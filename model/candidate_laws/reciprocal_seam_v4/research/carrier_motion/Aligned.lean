import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Comparisons on the registered three-contact patch.
The contact table, exact path counts, detector metric, and the choice of
pairs are separate inputs. No duration or matching law is assumed here. -/
namespace ReciprocalSeamV4.Aligned

/-- Any scalar antisymmetric table on the three contacts. The signed
counts of the contacts are a, b, h-a-b. The two types have h = 0, 1. -/
def read (a b h u v w : ℝ) : ℝ := a*u + b*v + (h-a-b)*w

theorem twoTranslations (a b h u v w : ℝ) :
    read a b h u v w = a*(u-w) + b*(v-w) + h*w := by
  unfold read
  ring

/-- Outside the two translation directions only the type can remain. -/
theorem layer (a b h u v w : ℝ) (hu : u=w) (hv : v=w) :
    read a b h u v w = h*w := by
  rw [twoTranslations, hu, hv]
  ring

/-- For an arbitrary linear detector the calibrated third contact
is -t times the sum of the first two. -/
theorem plane (a b h u v t : ℝ) :
    read a b h u v (-t*(u+v)) =
      (a+t*(a+b-h))*u + (b+t*(a+b-h))*v := by
  unfold read
  ring

/-- In a pair sorted by the transverse reading the two offsets are
(-w,-z) and (w,z) about the centre. Start with w = 0. At the end
allow the axial readings to disagree. The wrong matching costs 4 z z'. -/
theorem compare (x y z z' w : ℝ) (ha : 0 ≤ z) (hb : 0 ≤ z') :
    min (((x-w)^2 + (y-z'+z)^2 + (x+w)^2 + (y+z'-z)^2)/2)
        (((x-w)^2 + (y-z'-z)^2 + (x+w)^2 + (y+z'+z)^2)/2) =
    x^2 + y^2 + (z'-z)^2 + w^2 := by
  rw [min_eq_left]
  · ring
  · nlinarith [mul_nonneg ha hb]

/-- A three-coordinate prediction is exact precisely when the
two final axial readings agree. -/
theorem exactWhenAligned (d x y z w : ℝ)
    (cost : d=x^2+y^2+z^2+w^2) :
    d=x^2+y^2+z^2 ↔ w=0 := by
  constructor
  · intro h
    have hz : w^2=0 := by linarith
    simpa using hz
  · intro h
    rw [cost,h]
    ring

/-- Independently measured second moments of the two source readings. -/
theorem spread (y z : ℝ) :
    ((y-z)^2+(y+z)^2)/2 - ((y-z+(y+z))/2)^2 = z^2 := by ring

/-- The squared range is affine in the axial advance on the three
contact classes. The slope changes sign on reversing the type. -/
theorem equalRange (x y r s k m : ℝ) (nz : k ≠ 0)
    (first : r=k*x+m) (second : s=k*y+m) : r=s ↔ x=y := by
  rw [first, second, add_left_inj, mul_right_inj' nz]

/-- If two starting readings have equal axial part, the next axial
readings agree exactly when the two squared ranges agree. -/
theorem keepRow (p q x y r s k m : ℝ) (aligned : p=q) (nz : k ≠ 0)
    (first : r=k*x+m) (second : s=k*y+m) :
    p+x=q+y ↔ r=s := by
  rw [aligned, add_right_inj, equalRange x y r s k m nz first second]

/-- The signed triple product of three measured changes:
both take u, both take v, and the lower takes v while the upper takes u. -/
theorem volume (a b : ℝ) :
    a*((-b)*b-0*0) - b*(a*b-0*a) + 0*(a*0-(-b)*a) =
    -2*a*b^2 := by ring

/-- In short-contact units the axial reading is p k - e. Exact
ranges fix the integer coefficient k^2 - 2 k e of the irrational p. -/
theorem axialSquare (p k e : ℝ) (gold : p^2=p+1) :
    (p*k-e)^2 = 2*(p-1)*e*(p*k-e) +
      (k^2-2*k*e-e^2) + p*(k^2-2*k*e+2*e^2) := by
  have h : (p^2-p-1)*(k^2-2*k*e)=0 := by
    rw [gold]
    ring
  linarith only [h]

/-- After the parity, mean and coefficient comparisons on a single
shell, a round second moment forces the squared range to vanish. -/
theorem shell (q e d : ℝ) (bound : -e^2 ≤ q)
    (irrationalPart : q=3*(q+2*e^2)) (rationalPart : d=3*(q-e^2)) :
    q=0 ∧ d=0 := by
  constructor <;> nlinarith [sq_nonneg e]

assert_no_sorry twoTranslations
assert_no_sorry layer
assert_no_sorry plane
assert_no_sorry compare
assert_no_sorry exactWhenAligned
assert_no_sorry spread
assert_no_sorry equalRange
assert_no_sorry keepRow
assert_no_sorry volume
assert_no_sorry axialSquare
assert_no_sorry shell

end ReciprocalSeamV4.Aligned
