import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/- Local phase algebra in the c4 displacement convention. A separate
   calculation supplies the measured currents and the phase branch. -/
namespace ReciprocalSeam.Hands
noncomputable section
set_option autoImplicit false

/-- Imaginary part of the inner product of two complex displacements. -/
def im (a b c d : ℝ) := a*d-b*c

/-- A common real kick does not change the relative phase once the Weyl
    phases and the overlap are both included. -/
theorem common (a b c d k : ℝ) :
    -k*(d-b) + im (a+k) b (c+k) d = im a b c d := by
  unfold im
  ring

theorem rotate (a b c d x y : ℝ) (hu : x^2+y^2 = 1) :
    im (x*a+y*b) (x*b-y*a) (x*c+y*d) (x*d-y*c) = im a b c d := by
  calc
    _ = (x^2+y^2)*im a b c d := by unfold im; ring
    _ = _ := by rw [hu, one_mul]

/-- Moving the left arm for readout changes the overlap phase by twice
    the analyser displacement times the imaginary part of the arm mean. -/
theorem read (a b c d k : ℝ) :
    k*b + im (a+k) b c d = im a b c d + 2*k*((b+d)/2) := by
  unfold im
  ring

/-- In the real displacement basis a mode with real and imaginary
    coordinates a,b has electric reading r*(a+λb/(6ω)). A meter
    displacement k denotes physical current r*k in that mode. -/
theorem transverse (a b k r ω lam : ℝ) (hω : 0 < ω) (hr : r^2 = 36*ω) :
    2*k*((1-lam/18)*b-ω*a/3-b) =
      -(r*k)*(r*(a+lam*b/(6*ω)))/54 := by
  field_simp
  nlinarith only [congrArg (fun z : ℝ => z*k*(6*ω*a+lam*b)) hr]

/-- At fixed endpoints the read path and direct path have equal
    longitudinal currents. -/
theorem longitudinal (x y k : ℝ) (hk : k = y-x) :
    -(y^2-x^2)/108 = -k*((x+y)/2)/54 := by
  rw [hk]
  ring

/-- A linear phase contribution of either pulse sign cancels. -/
theorem polarities (dose nuisance : ℝ) :
    ((-dose/54+nuisance)+(-dose/54-nuisance))/2 = -dose/54 := by ring

/-- If local elapsed time alone changes two lines with constant gains,
    the two-by-two determinant vanishes across two intervals. -/
theorem common_interval (g h s t : ℝ) :
    (g*s)*(h*t) - (g*t)*(h*s) = 0 := by ring

assert_no_sorry common
assert_no_sorry rotate
assert_no_sorry read
assert_no_sorry transverse
assert_no_sorry longitudinal
assert_no_sorry polarities
assert_no_sorry common_interval
end
end ReciprocalSeam.Hands
