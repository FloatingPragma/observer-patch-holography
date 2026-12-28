import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace OPH.FourObserverEcho

/-- Cartesian coordinates in a proposed Euclidean reconstruction. -/
structure Vec where
  x : ℝ
  y : ℝ
  z : ℝ

def dot (u v : Vec) : ℝ := u.x*v.x + u.y*v.y + u.z*v.z

def triple (u v w : Vec) : ℝ :=
  u.x*(v.y*w.z-v.z*w.y) + u.y*(v.z*w.x-v.x*w.z) + u.z*(v.x*w.y-v.y*w.x)

/-- The Gram determinant is the squared scalar triple product. -/
theorem gram (u v w : Vec) :
    (triple u v w)^2 = dot u u * dot v v * dot w w
        + 2 * dot u v * dot u w * dot v w - dot u u * (dot v w)^2
        - dot v v * (dot u w)^2 - dot w w * (dot u v)^2 := by
  unfold triple dot
  ring

/-- Three rays from observer 564, in units of the short length s. The edge
between the first two endpoints measures s. Each edge to the remaining
endpoint measures r*s. V is the tetrahedron's volume in units of s cubed. -/
theorem echo_volume (u v w : Vec) (r V : ℝ)
    (uu : dot u u = 1) (vv : dot v v = 1) (ww : dot w w = 1)
    (short : dot u v = 1/2) (leg₁ : dot u w = 1-r^2/2)
    (leg₂ : dot v w = 1-r^2/2) (volume : (6*V)^2 = (triple u v w)^2) :
    144*V^2 = 3-(r^2-2)^2 := by
  rw [gram, uu, vv, ww, short, leg₁, leg₂] at volume
  linarith only [volume]

/-- In units of s a short return has duration one, a long one r.
The blocks at 312 and 444 yield the two tight threefold-distortion bounds. -/
theorem aspect (r : ℝ) (at312 : 3/2 ≤ 3*(r-1))
    (at444 : r-1 ≤ 3/4) : 3/2 ≤ r ∧ r ≤ 7/4 := by
  constructor <;> linarith

/-- For the lower bound, 444 alone can bound the extra tick by three
times its own mean of the four earlier ticks. Earlier arrivals at either
other home supply only the strict inequality r > 1. -/
theorem one_clock_lower (r V : ℝ) (shorter : 1 < r) (at444 : r-1 ≤ 3/4)
    (shape : 144*V^2 = 3-(r^2-2)^2) : 479 ≤ (192*V)^2 := by
  have rl : 1 ≤ r^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr shorter.le) (show 0 ≤ r+1 by linarith)]
  have rh : r^2 ≤ 49/16 := by
    nlinarith only [mul_nonneg (show 0 ≤ 7/4-r by linarith)
      (show 0 ≤ 7/4+r by linarith)]
  have sq := mul_nonneg (sub_nonneg.mpr rh) (show 0 ≤ r^2-2+17/16 by linarith)
  nlinarith only [shape,sq]

/-- Squared volume bounds, retaining rational constants throughout. -/
theorem bounded_shape (r V : ℝ) (lo : 3/2 ≤ r) (hi : r ≤ 7/4)
    (shape : 144*V^2 = 3-(r^2-2)^2) :
    479 ≤ (192*V)^2 ∧ (48*V)^2 ≤ 47 := by
  have rl : 9/4 ≤ r^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr lo) (show 0 ≤ r+3/2 by linarith)]
  have rh : r^2 ≤ 49/16 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr hi) (show 0 ≤ 7/4+r by linarith)]
  have pl : 0 ≤ (r^2-2)^2 - (1/4:ℝ)^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr rl) (show 0 ≤ r^2-2+1/4 by linarith)]
  have ph : (r^2-2)^2 ≤ (17/16:ℝ)^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr rh) (show 0 ≤ r^2-2+17/16 by linarith)]
  constructor <;> linarith only [shape,pl,ph]

end OPH.FourObserverEcho
