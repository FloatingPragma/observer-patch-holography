import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local end ranges on the Level 202 survey. Observable inputs are the
three crossing counts, two assignments and independently read distances.
The booking schedule and the archive coverage are separate premises. -/
namespace ReciprocalSeamV4.Destinations

/-- The two planes appear even in the separately measured distances. -/
theorem separate (i j k c : ℝ) :
    (1+c)*(i^2+j^2+k^2)-c*(i+j+k)^2 =
    (1+c)/2 * (3*(i+j-2*(i+j+k)/3)^2+(i-j)^2) +
    (1-2*c)/3*(i+j+k)^2 := by ring

/-- With axial difference x, normal difference n, centre difference y
and nonnegative half separations z and w, sorting is optimal. -/
theorem sorted (x n y z w : ℝ) (hz : 0 ≤ z) (hw : 0 ≤ w) :
    min ((x^2+n^2+(y-z+w)^2 + (x^2+n^2+(y+z-w)^2))/2)
        ((x^2+n^2+(y-z-w)^2 + (x^2+n^2+(y+z+w)^2))/2) =
      x^2+n^2+y^2+(z-w)^2 := by
  rw [min_eq_left (by nlinarith [mul_nonneg hz hw])]
  ring

/-- A bound on the number of second counts at fixed first count.
A nonnegative first count shortens the interval on the right.
A nonpositive one shortens it on the left. -/
theorem interval (s i j k : ℤ) (total : i+j+k=0)
    (jl : -s ≤ j) (ju : j ≤ s) (kl : -s ≤ k) (ku : k ≤ s) :
    (0 ≤ i → -s ≤ j ∧ j ≤ s-i) ∧
    (i ≤ 0 → -s-i ≤ j ∧ j ≤ s) := by
  constructor
  · intro _
    exact ⟨jl, by linarith⟩
  · intro _
    exact ⟨by linarith, ju⟩

/-- The signed triple count in the hexagon grows by six times the radius. -/
theorem shell (n : ℕ) :
    1+3*n*(n+1)+6*(n+1) = 1+3*(n+1)*(n+2) := by ring

/-- One component from two of the four range columns. -/
theorem difference (x d a b : ℝ) (hd : 0 < d) :
    ((x^2+a^2+b^2)-((x-d)^2+a^2+b^2)+d^2)/(2*d)=x := by
  apply (div_eq_iff (by linarith : 2*d ≠ 0)).mpr
  ring

/-- Same axial and transverse means, opposite displacement in extent.
The first three references have zero extent change. -/
theorem fourth (x y z d : ℝ) :
    (x^2+y^2+(-z-d)^2)-(x^2+y^2+(z-d)^2)=4*z*d := by ring

assert_no_sorry separate
assert_no_sorry sorted
assert_no_sorry interval
assert_no_sorry shell
assert_no_sorry difference
assert_no_sorry fourth
end ReciprocalSeamV4.Destinations
