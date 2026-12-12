import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Algebra for independently prepared neutral groups. The harmonic support,
calibrated swaps and the integrated retarded kernel are separate premises.
-/

namespace ReciprocalSeam.NeutralScans
noncomputable section
set_option autoImplicit false

/-- Mean cosines at one and two corners for equal ±1, and for weights
2/3, 1/6, 1/6 on 0, +2 and −2. Opposite sines cancel in both mixtures. -/
theorem windings :
    ((1/2 + 1/2)/2 : ℝ) = 1/2 ∧
    ((-1/2 - 1/2)/2 : ℝ) = -1/2 ∧
    (2/3 + (1/6 + 1/6)*(-1/2) : ℝ) = 1/2 := by
  norm_num

def curvature (z a b c : ℝ) := (43*z - 48*a - 16*b + 21*c)/6

/-- Six possible phase sites. Exactly two distinguish a pair of different
endpoints. The first argument of each reader is its untwisted coherence. -/
def work (u x : ℝ) := 1 - u*(2+x)/3
def port (v x : ℝ) := 1/3 + (2/9)*v*(2+x)/3

theorem calibration (u v x y z : ℝ) :
    -3*curvature (work u 1) (work u x) (work u y) (work u z)
      = u*curvature 1 x y z ∧
    -(27/2)*curvature (port v 1) (port v x) (port v y) (port v z)
      = -v*curvature 1 x y z := by
  unfold curvature work port
  constructor <;> ring

theorem native_lines :
    curvature 1 1 1 1 = 0 ∧
    curvature 1 (1/2) (-1/2) (-1) = 1 ∧
    curvature 1 (-1) 1 (-1) = 9 := by
  unfold curvature
  norm_num

/-- One axial kick of 2π reverses four rim coherences. The second
coherence is absent from this work comparison at every kick. -/
theorem recoil (f : ℝ) :
    ((1 - (f/2)*(2-4)/6) - (1-f/2))/8 = f/12 := by ring

/-- r, s are the first two consecutive cosines at an arbitrary bearing.
The next is s−r and the last three are their negatives. For the transverse
projection use √3 times the corresponding sines. This contracts the
ordered front expression of ASYMPTOTIC.md §5 after source averaging. -/
def corner (x : ℝ) := x*(3*x^2-5/2)/2

theorem angular (r s : ℝ) (h : r^2+s^2-r*s = 3/4) :
    r*corner r + s*corner s + (s-r)*corner (s-r) = -3/16 ∧
    (r-2*s)*corner r + (2*r-s)*corner s + (r+s)*corner (s-r) = 0 := by
  unfold corner
  constructor
  · calc
      _ = 3*(r^2+s^2-r*s)^2 - (5/2)*(r^2+s^2-r*s) := by ring
      _ = _ := by rw [h]; norm_num
  · ring

/-- Both ambient detunings reverse when the source positions are inverted
about their respective ring centres. The leading single kernel is odd. -/
theorem mixed (a b k : ℝ) : a*b*k + (-a)*(-b)*(-k) = 0 := by ring

/-- One lower of mass l and three colours of mass m. The phase on the
weighted centroid gives equal initial velocity increments. -/
theorem translation (l m : ℝ) (hl : 0 < l) (hm : 0 < m) :
    let M := l+3*m
    (l/M)/l = (m/M)/m ∧ (l/M)^2/l + 3*(m/M)^2/m = 1/M := by
  dsimp
  have hp : 0 < l+3*m := add_pos hl (mul_pos (by norm_num) hm)
  constructor <;> field_simp

/-- S is the isolated source factor and T the mass-weighted sum of
probe factors for one unit. C includes the propagation constants. -/
def inward (C S T M n r : ℝ) := C*(n*S)*(r*T/(r*M))

theorem copies (C S T M n r : ℝ) (hm : 0 < M) (hn : 0 < n) (hr : 0 < r) :
    inward C S T M n r / (n*M) = C*S*T/M^2 ∧
    inward C S (-T) M n r = -inward C S T M n r := by
  unfold inward
  constructor
  · field_simp
  · ring

assert_no_sorry windings
assert_no_sorry calibration
assert_no_sorry native_lines
assert_no_sorry recoil
assert_no_sorry angular
assert_no_sorry mixed
assert_no_sorry translation
assert_no_sorry copies
end
end ReciprocalSeam.NeutralScans
