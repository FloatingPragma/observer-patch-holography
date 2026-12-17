import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Terminal comparisons after one strict repair on the Level 202 guide.
The pilot Gram, response normalization, opening and transfer amplitudes
are measured or calibrated premises. Each identity concerns readings. -/
namespace ReciprocalSeamV4.Birth

/-- Half the sum of two signed powers. Apply to both pilot axes. -/
theorem moment (x y b : ℝ) :
    ((x-b)^2+(y-b)^2)/2 = ((x+y)/2-b)^2 + ((x-y)/2)^2 := by ring

def power (x y h u v : ℝ) : ℝ := (x-u)^2+(y-v)^2+h^2

/-- Three station reports in a triangular frame determine the
nonnegative height as well as the two planar readings. -/
theorem locate (x y h X Y H s u v : ℝ)
    (hs : s ≠ 0) (hv : v ≠ 0) (hh : 0 ≤ h) (hH : 0 ≤ H)
    (r : power x y h 0 0 = power X Y H 0 0)
    (p : power x y h s 0 = power X Y H s 0)
    (q : power x y h u v = power X Y H u v) :
    x=X ∧ y=Y ∧ h=H := by
  unfold power at r p q
  have hx : x=X := by
    apply mul_left_cancel₀ hs
    linarith only [r,p]
  subst X
  have hy : y=Y := by
    apply mul_left_cancel₀ hv
    linarith only [r,q]
  subst Y
  refine ⟨rfl,rfl,?_⟩
  nlinarith [r]

/-- Triple product from the birth to wide, left, and rightmost
outcomes at the same write. The shared centre fixes two zero entries. -/
def det (a b c d e f g h i : ℝ) : ℝ :=
  a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

theorem independent (a b z y w : ℝ) (hb : 0 < b) (hz : 1/2 < z) :
    let d := det 0 0 (z-1/2) (-a/2) (-b/2) y (b/2) 0 w
    d=(z-1/2)*b^2/4 ∧ 0<d := by
  unfold det
  dsimp
  constructor
  · ring
  · have h : 0 < (z-1/2)*(b^2/4) :=
      mul_pos (sub_pos.mpr hz) (by nlinarith [sq_pos_of_pos hb])
    linarith only [h]

/-- Two different senses of change. The internal direction is retained
in the cost on the left. The scalar comparison uses only its magnitude. -/
theorem orientation (dx dy s t c : ℝ) :
    dx^2 + dy^2 + (s^2+t^2-2*c) =
      dx^2+dy^2+(s-t)^2+2*(s*t-c) := by ring

/-- An odd response above one half excludes the two incoherent orders
on the sector of one upper and one lower, with their recorded fluxes. -/
theorem odd (p q cross : ℝ) :
    (p+q)/2 < (p+q-2*cross)/2 ↔ cross<0 := by
  constructor <;> intro h <;> linarith

/-- A layer containing just one moving endpoint of each aligned pair.
The measured mismatch sectors must be disjoint before applying this. -/
theorem leave (p q r s a b c d L : ℝ)
    (mass : p+q+r+s=1) (hp : 0≤p) (hq : 0≤q) (hr : 0≤r) (hs : 0≤s)
    (ha : L≤a) (hb : L≤b) (hc : L≤c) (hd : L≤d) :
    L ≤ a*p+b*q+c*r+d*s := by
  calc
    L = L*(p+q+r+s) := by rw [mass,mul_one]
    _ ≤ _ := by
      nlinarith [mul_le_mul_of_nonneg_right ha hp, mul_le_mul_of_nonneg_right hb hq,
        mul_le_mul_of_nonneg_right hc hr, mul_le_mul_of_nonneg_right hd hs]

assert_no_sorry moment
assert_no_sorry locate
assert_no_sorry independent
assert_no_sorry orientation
assert_no_sorry odd
assert_no_sorry leave

/-- For four putative Euclidean positions, sum this identity in
each coordinate. If the side sum equals the diagonal sum, every
coordinate has identical diagonal midpoints. -/
theorem midpointGap (a b c d : ℝ) :
    (a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2-(a-b)^2-(c-d)^2 =
      (a+b-c-d)^2 := by ring

/-- A fifth position then gives the same difference of sums of
squared distances as half the difference of diagonal squares. -/
theorem fifth (a b c d t : ℝ) (m : a+b=c+d) :
    2*((a-t)^2+(b-t)^2-(c-t)^2-(d-t)^2)=(a-b)^2-(c-d)^2 := by
  linear_combination (a+b+c+d-4*t)*m

/-- The four changes of centroid are affine, and their unsigned
orientation terms against the horizontal pair are 0,0,ab/4,ab/4. -/
theorem discrepancy (a b : ℝ) :
    -2*(0+0-a*b/4-a*b/4) = a*b := by ring

assert_no_sorry midpointGap
assert_no_sorry fifth
assert_no_sorry discrepancy

end ReciprocalSeamV4.Birth
