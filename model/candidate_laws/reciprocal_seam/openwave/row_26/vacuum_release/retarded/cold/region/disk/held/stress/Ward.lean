import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The local c2 work and pressure at h=1/3, κ=18.
The face locations, unit normals and readings enter through the displayed
neighbour sums. These statements do not assume a continuum metric. -/
namespace ReciprocalSeam.Held
noncomputable section
set_option autoImplicit false

/-- On an oriented seam i→j, e=z_j−z_i. The per-face work change
splits into a flux term from i and the change of half a shared square. -/
theorem transport (a b e r : ℝ) (step : r = e+(b-a)/3) :
    (a*(e+r)/3+(r^2-e^2)/2)/108 = (a+b)*(e+r)/648 := by
  rw [step]
  ring

def impulse (a b e : ℝ) : ℝ := -(a+b)*e/54

/-- The current across a seam equals c² times its two half-step momenta
averaged at the common magnetic sample. -/
theorem current (a b e r : ℝ) :
    -(a+b)*(e+r)/648 = (1/6)*((impulse a b e + impulse a b r)/2) := by
  unfold impulse
  ring

/-- A purely magnetic displacement leaves a momentum difference
proportional to the magnetic work jump. The correcting current reverses it. -/
theorem pressure (a b : ℝ) :
    impulse a b ((b-a)/3) = (2/3)*(a^2/108-b^2/108) ∧
    impulse a b ((a-b)/3) = -impulse a b ((b-a)/3) := by
  unfold impulse
  constructor <;> ring

/-- The two axes are 60 degrees apart. x,y and r,s give projections
of two unit tests on those axes. The right side is their inner product
times the face work, also for nonunit tests. -/
theorem virial (o x y r s w : ℝ) :
    (2/3)*w*((o+x/2)*r+(o+y/2)*s+(o+(y-x)/2)*(s-r)
             -(o-x/2)*r-(o-y/2)*s-(o-(y-x)/2)*(s-r)) =
      w*(4/3)*(x*r+y*s-(x*s+y*r)/2) := by ring

/-- Per input face, change of the quadratic moment on one release.
x and y are projections of its position relative to any fixed origin. -/
theorem spread (x y w : ℝ) :
    w/18*((1+2*x)+(1+2*y)+(1+2*(y-x))+
          (1-2*x)+(1-2*y)+(1-2*(y-x))) = 2*(1/6)*w := by ring

assert_no_sorry transport
assert_no_sorry current
assert_no_sorry pressure
assert_no_sorry virial
assert_no_sorry spread
end
end ReciprocalSeam.Held
