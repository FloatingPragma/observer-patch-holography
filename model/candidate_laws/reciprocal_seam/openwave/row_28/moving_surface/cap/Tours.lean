import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Equal-radius tours. The optical distance law, timelike static domain,
Cauchy–Schwarz and convexity of sinh are inputs to these scalar checks. -/

namespace ReciprocalSeam.MovingSurface.Tours

/-- The projections are v · uᵢ. Their mean is v · w. -/
theorem mean_shift {C S a b c f g h m : ℝ}
    (one : f = C+a*S) (two : g = C+b*S) (three : h = C+c*S)
    (mean : m = (f+g+h)/3) :
    m-C = (a+b+c)/3*S := by
  rw [mean, one, two, three]
  ring

/-- a,b,c are pairwise inner products, W is the squared norm of the
mean direction. p,q,r are squared hyperbolic sines of half-lengths. -/
theorem angular {a b c W S p q r A : ℝ}
    (directions : W = (3+2*(a+b+c))/9)
    (first : p = S^2*(1-a)/2) (second : q = S^2*(1-b)/2)
    (third : r = S^2*(1-c)/2) (mean : A = (p+q+r)/3) :
    4*A = 3*S^2*(1-W) := by
  rw [mean, first, second, third, directions]
  ring

theorem projection {m C S u W : ℝ} (mean : m-C = u*S) (cs : u^2 ≤ W) :
    (C-m)^2 ≤ S^2*W := by
  rw [show C-m = -(m-C) by ring, mean, neg_sq, mul_pow, mul_comm]
  exact mul_le_mul_of_nonneg_left cs (sq_nonneg S)

/-- H = sinh(x/2), S = sinh x, C = cosh x. -/
theorem ceiling {m C S W A H : ℝ} (angular_mean : 4*A = 3*S^2*(1-W))
    (projected : (C-m)^2 ≤ S^2*W) (identity : S^2 = C^2-1)
    (half : 2*H^2 = C-1) :
    A ≤ 3/4*(2*m*(C-1)-(m-1)^2) ∧ A ≤ 3*m*H^2 := by
  have first : A ≤ 3/4*(2*m*(C-1)-(m-1)^2) := by
    linarith only [angular_mean, projected, identity]
  refine ⟨first, ?_⟩
  rw [← half] at first
  linarith only [first, sq_nonneg (m-1)]

/-- Convexity for t ≥ 1/2 gives each of the three lower bounds. -/
theorem minimum_ratio {t H p q r A m : ℝ} (positive : 0 < H)
    (ab : (2*t*H)^2 ≤ p) (bc : (2*t*H)^2 ≤ q) (ca : (2*t*H)^2 ≤ r)
    (mean : A = (p+q+r)/3) (upper : A ≤ 3*m*H^2) :
    4*t^2 ≤ 3*m := by
  apply le_of_mul_le_mul_right _ (pow_pos positive 2)
  linarith only [ab, bc, ca, mean, upper]

theorem contradiction {t m : ℝ} (necessary : 4*t^2 ≤ 3*m)
    (lower : 918/1000 ≤ t) (upper : m ≤ 1002/1000) : False := by
  nlinarith [sq_nonneg (t-918/1000)]

assert_no_sorry mean_shift
assert_no_sorry angular
assert_no_sorry projection
assert_no_sorry ceiling
assert_no_sorry minimum_ratio
assert_no_sorry contradiction
end ReciprocalSeam.MovingSurface.Tours
