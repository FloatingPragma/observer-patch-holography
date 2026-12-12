import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Region
set_option autoImplicit false

/-- Once the two regional derivatives have opposite signs, the common
second moment drops out with this sign convention. -/
theorem twoCuts (x y n d b : ℝ) (inner : -x*n=n^2-b)
    (outer : y*(n+d)=(n+d)^2-b) :
    x*n+y*(n+d)=d*(2*n+d) := by linarith

/-- No pair of distinct positive integer counts gives both observed
responses under the common-kernel identification. -/
theorem noPair (x y : ℝ) (n d : ℕ) (hn : 0<n) (hd : 0<d)
    (h₁ : 56954/10000 < x) (h₂ : x < 56958/10000)
    (k₁ : 25191/10000 < y) (k₂ : y < 25196/10000)
    (eq : x*n+y*(n+d)=d*(2*(n:ℝ)+d)) : False := by
  have nn : (1:ℝ) ≤ n := by exact_mod_cast hn
  have dd : (1:ℝ) ≤ d := by exact_mod_cast hd
  have lo : 3 ≤ d := by
    by_contra! h
    have w : (d:ℝ) ≤ 2 := by exact_mod_cast (show d≤2 by omega)
    nlinarith [mul_pos (sub_pos.mpr h₁) (show (0:ℝ)<n by linarith),
      mul_pos (sub_pos.mpr k₁) (show (0:ℝ)<n+d by linarith),
      mul_le_mul_of_nonneg_right w (show (0:ℝ)≤2*n+d by linarith)]
  have hi : d ≤ 4 := by
    by_contra! h
    have w : (5:ℝ) ≤ d := by exact_mod_cast (show 5≤d by omega)
    nlinarith [mul_pos (sub_pos.mpr h₂) (show (0:ℝ)<n by linarith),
      mul_pos (sub_pos.mpr k₂) (show (0:ℝ)<n+d by linarith),
      mul_le_mul_of_nonneg_right w (show (0:ℝ)≤2*n+d by linarith)]
  rcases (show d=3 ∨ d=4 by omega) with p|p
  · subst d
    norm_num at eq
    nlinarith [mul_pos (sub_pos.mpr h₁) (show (0:ℝ)<n by linarith),
      mul_pos (sub_pos.mpr k₁) (show (0:ℝ)<n by linarith)]
  · subst d
    norm_num at eq
    rcases (show n≤27 ∨ 28≤n by omega) with h|h
    · have lim : (n:ℝ) ≤ 27 := by exact_mod_cast h
      nlinarith [mul_pos (sub_pos.mpr h₂) (show (0:ℝ)<n by linarith),
        mul_pos (sub_pos.mpr k₂) (show (0:ℝ)<n by linarith)]
    · have lim : (28:ℝ) ≤ n := by exact_mod_cast h
      nlinarith [mul_pos (sub_pos.mpr h₁) (show (0:ℝ)<n by linarith),
        mul_pos (sub_pos.mpr k₁) (show (0:ℝ)<n by linarith)]

assert_no_sorry twoCuts
assert_no_sorry noPair
end ReciprocalSeam.Region
