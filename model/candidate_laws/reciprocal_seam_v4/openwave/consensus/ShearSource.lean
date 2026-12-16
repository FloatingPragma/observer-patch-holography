import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite contrasts of two stipulated covariances. The square uses signed
edge averages in counterclockwise order, starting on its bottom edge. -/

namespace ReciprocalSeam.ShearSource
noncomputable section

def cov (s x y z X Y Z : ℝ) :=
  ((x*z + s*y)*(X*Z + s*Y) + (y*z - s*x)*(Y*Z - s*X))/4

def contrast (x y z X Y Z : ℝ) := cov 1 x y z X Y Z - cov (-1) x y z X Y Z

theorem difference (x y z X Y Z : ℝ) :
    contrast x y z X Y Z = (z-Z)*(x*Y-y*X)/2 := by
  unfold contrast cov
  ring

theorem line (x y z u v w t t' : ℝ) :
    contrast (x+t*u) (y+t*v) (z+t*w) (x+t'*u) (y+t'*v) (z+t'*w) =
      -(t-t')^2*w*(x*v-y*u)/2 := by
  rw [difference]
  ring

def Sxz (y : ℝ) := -y/2
def Syz (x : ℝ) := x/2

theorem circulation (x y a : ℝ) :
    2*a*(Sxz (y-a) + Syz (x+a) - Sxz (y+a) - Syz (x-a)) = 4*a^2 := by
  unfold Sxz Syz
  ring

/-- A common potential at the four corners forces the sum of the
oriented edge averages to vanish. -/
theorem telescope (a p q r s : ℝ) :
    (q-p)/(2*a) + (r-q)/(2*a) + (s-r)/(2*a) + (p-s)/(2*a) = 0 := by
  ring

/-- Any zero-sum alternative within ε on each side must allow ε ≥ a/2.
The bound is attained on the centred square by four zero readings. -/
theorem resolution {x y a b r t l ε : ℝ} (closed : b+r+t+l = 0)
    (bottom : |Sxz (y-a) - b| ≤ ε) (right : |Syz (x+a) - r| ≤ ε)
    (top : |-Sxz (y+a) - t| ≤ ε) (left : |-Syz (x-a) - l| ≤ ε) :
    a/2 ≤ ε := by
  unfold Sxz at bottom top
  unfold Syz at right left
  linarith only [closed, (abs_le.mp bottom).2, (abs_le.mp right).2,
    (abs_le.mp top).2, (abs_le.mp left).2]

assert_no_sorry difference
assert_no_sorry line
assert_no_sorry circulation
assert_no_sorry telescope
assert_no_sorry resolution

end
end ReciprocalSeam.ShearSource
