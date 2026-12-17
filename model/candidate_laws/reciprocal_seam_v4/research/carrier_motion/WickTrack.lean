import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.WickTrack

variable {R : Type} [CommRing R]

def delta (a : R) (f : R → R) : R → R := fun x => f (x+a)-f x

/-- Four matched on/off switches remove the entire square. -/
theorem blank (x a b c d r : R) :
    delta a (delta b (delta c (delta d (fun z => z^2-r)))) x = 0 := by
  simp only [delta]
  ring

/-- Vacuum subtraction leaves the four distinct increments. -/
theorem product (x a b c d r : R) :
    delta a (delta b (delta c (delta d (fun z => z^4-6*r*z^2+3*r^2)))) x
      = 24*a*b*c*d := by
  simp only [delta]
  ring

/-- The two measured panels recover both signed fractions up to the
same measured denominator, even if either reference vanishes. -/
theorem inverse (u v s t : R) :
    let z := s*v-t*u
    let w := s*u+t*v
    z*v+w*u=s*(v^2+u^2) ∧ w*v-z*u=t*(v^2+u^2) := by
  dsimp
  constructor <;> ring

/-- The real and imaginary cubic contributions give the fourth wave. -/
theorem fourth (u v s t : R) :
    (s*v-t*u)*(u^3-3*u*v^2)+(s*u+t*v)*(3*u^2*v-v^3) =
    4*s*(u^3*v-u*v^3)-t*(u^4-6*u^2*v^2+v^4) := by ring

/-- The measured norm cancels the calibrated scale in the trajectory. -/
theorem radius (u v s t : R) :
    let z := s*v-t*u
    let w := s*u+t*v
    v^2+u^2+z^2+w^2=(v^2+u^2)*(1+s^2+t^2) := by
  dsimp
  ring

/-- For any common coherent detection factor, the located difference
and the unlocated bin have the same scale, even away from unit intensity. -/
theorem unlocated (s t re im a g p q : R)
    (total : p+q=g*a^2*(1+s^2+t^2))
    (contrast : (p-q)*(1+s^2+t^2)=(p+q)*(re*s-im*t))
    (nz : ∀ x y : R, x*(1+s^2+t^2)=y*(1+s^2+t^2) → x=y) :
    p-q=g*a^2*(re*s-im*t) := by
  apply nz
  rw [contrast,total]
  ring

assert_no_sorry unlocated
assert_no_sorry blank
assert_no_sorry product
assert_no_sorry inverse
assert_no_sorry fourth
assert_no_sorry radius

end ReciprocalSeamV4.WickTrack
