import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Level 202. The port comparisons, releases and journal receipts are
measured premises. These identities refer to the two calibrated ends. -/
namespace ReciprocalSeamV4.Ends

theorem inventory (u v : ℕ) (hu : u = 0 ∨ u = 1) (hv : v = 0 ∨ v = 1) :
    (u+4*v)%4=u ∧ (u+4*v)/4=v := by
  rcases hu with hu | hu <;> rcases hv with hv | hv <;> rw [hu,hv] <;> decide

/-- For equal-length local responses, retain the two squares before averaging. -/
theorem keep (x y : ℝ) :
    (x^2+y^2)/2 = ((x+y)/2)^2+((x-y)/2)^2 := by ring

/-- In the indicated symmetric quadratic class, unit calibration on both
an antipodal contact and an oblique one determines the cross coefficient. -/
theorem weights (b k c : ℝ) (hc : c < 1)
    (u : 2*b+2*k=1) (w : 2*b+2*k*c=1) : b=1/2 ∧ k=0 := by
  have z : k*(1-c)=0 := by linear_combination (u-w)/2
  have hk := (mul_eq_zero.mp z).resolve_right (by linarith)
  exact ⟨by linarith, hk⟩

def gram (c : ℝ) := 1+2*(-c)^3-3*c^2

theorem positive (c : ℝ) (hc : 5*c^2=1) (hp : 0<c) :
    gram c=(1+c)^2*(1-2*c) ∧ 0 < gram c := by
  have hh : 0<1-2*c := by nlinarith
  have ident : gram c=(1+c)^2*(1-2*c) := by unfold gram; ring
  exact ⟨ident, ident.symm ▸ mul_pos (by nlinarith) hh⟩

/-- The summed signed comparison depends only on the type difference h. -/
theorem height (m n h a : ℝ) :
    m*a+n*a+(h-m-n)*a=h*a := by ring

theorem length (i j k c : ℝ) :
    i^2+j^2+k^2-2*c*(i*j+j*k+k*i) =
    (1+c)*(i^2+j^2+k^2)-c*(i+j+k)^2 := by ring

def vol (a b c d e f g h i : ℝ) : ℝ :=
    a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

/-- Coordinates of the two displacements for outcomes O,A,C with the
other tag back at launch, followed by centres at fixed separation.
Rows (a,b,c), (d,e,f), (g,h,i) are the three signed unit responses. -/
theorem moves (a b c d e f g h i : ℝ) :
    vol d e f (d-a) (e-b) (f-c) (d-g) (e-h) (f-i) =
      -vol a b c d e f g h i ∧
    vol (g-d) (h-e) (i-f) (g-d-a) (h-e-b) (i-f-c) (-d) (-e) (-f) =
      vol a b c d e f g h i ∧
    vol ((d-g)/2) ((e-h)/2) ((f-i)/2) ((a-g)/2) ((b-h)/2) ((c-i)/2)
      ((a+2*d-g)/2) ((b+2*e-h)/2) ((c+2*f-i)/2) =
      -(vol a b c d e f g h i)/4 := by
  unfold vol
  exact ⟨by ring, by ring, by ring⟩

assert_no_sorry inventory
assert_no_sorry keep
assert_no_sorry weights
assert_no_sorry positive
assert_no_sorry height
assert_no_sorry length
assert_no_sorry moves
end ReciprocalSeamV4.Ends
