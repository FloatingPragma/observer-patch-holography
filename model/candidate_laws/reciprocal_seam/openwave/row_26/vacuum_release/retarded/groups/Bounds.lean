import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
An exact inverse problem on six-site mixtures. The inputs are total weights at
absolute winding 0,1,2,3. The two real correlations are the first and second
cosine moments. Comparisons assume the displayed angular and release model.
-/

namespace ReciprocalSeam.GroupBounds

noncomputable section
set_option autoImplicit false

def nearest (x y z w : ℝ) := x + (y-z)/2 - w
def chord (x y z w : ℝ) := x - (y+z)/2 + w

theorem span (x y z w : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : 0 ≤ z) (hw : 0 ≤ w) (hs : x+y+z+w = 1) :
    -(1/2) ≤ chord x y z w ∧ chord x y z w ≤ 1 := by
  unfold chord
  constructor <;> linarith

/-- Every chord in this interval can have exactly the same positive recoil. -/
theorem realize (b : ℝ) (lo : -(1/2) ≤ b) (hi : b ≤ 1) :
    let x := (1+2*b)/4
    let y := 2*(1-b)/3
    let w := (1+2*b)/12
    0 ≤ x ∧ 0 ≤ y ∧ 0 ≤ w ∧ x+y+w = 1 ∧
    nearest x y 0 w = 1/2 ∧ chord x y 0 w = b := by
  dsimp [nearest, chord]
  refine ⟨by linarith, by linarith, by linarith, by ring, by ring, by ring⟩

/-- Matching the odd antipodal sector as well selects the unit harmonics. -/
theorem odd (x y z w : ℝ) (hx : 0 ≤ x) (hz : 0 ≤ z)
    (hs : x+y+z+w = 1) (hk : nearest x y z w = 1/2)
    (hp : x-y+z-w = -1) :
    x = 0 ∧ y = 1 ∧ z = 0 ∧ w = 0 ∧ chord x y z w = -(1/2) := by
  unfold nearest at hk
  unfold chord
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- Error certificate for imperfect calibration of both moments. -/
theorem tolerance (x y z w e f : ℝ) (hx : 0 ≤ x) (hw : 0 ≤ w)
    (hz : 0 ≤ z) (hs : x+y+z+w = 1)
    (hk : 1/2-e ≤ nearest x y z w) (hp : x-y+z-w ≤ -1+f) :
    -(1/2) ≤ chord x y z w ∧ chord x y z w ≤ -(1/2)+e+f := by
  unfold nearest at hk
  unfold chord
  constructor <;> linarith

/-- The half-sum detects any common additive response under this model. -/
theorem null (g a p m e : ℝ) (hp : p = g+a) (hm : m = g-a)
    (hl : -e ≤ (p+m)/2) (hu : (p+m)/2 ≤ e) : -e ≤ g ∧ g ≤ e := by
  constructor <;> linarith

def scan (l u : ℝ) := (6/l + 18/u, 4-l-3*u, 9*l+3*u)

/-- Centred sources with equal translation inertia and total rim work. -/
theorem centred :
    scan (1/4) (3/8) = (72,21/8,27/8) ∧
    scan (11/24) (11/36) = (72,21/8,121/24) ∧
    (121/24 : ℝ) / (27/8) = 121/81 := by
  norm_num [scan]

assert_no_sorry centred
assert_no_sorry span
assert_no_sorry realize
assert_no_sorry odd
assert_no_sorry tolerance
assert_no_sorry null

end
end ReciprocalSeam.GroupBounds
