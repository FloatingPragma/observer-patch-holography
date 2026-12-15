import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Scalar part of the six-holder experiment. Geometry is a separate premise. -/
namespace ReciprocalSeam.ColourBalance

open Real

noncomputable def h (x : ℝ) := -x * log x

theorem slope {f : ℝ → ℝ} {v : ℝ} (hf : HasDerivAt f v 0) (hp : 0 < f 0) :
    HasDerivAt (fun t => h (f t)) (-(log (f 0) + 1) * v) 0 := by
  have hv := hf.neg.mul (hf.log hp.ne')
  convert hv using 1
  change _ = -v * log (f 0) + -(f 0) * (v / f 0)
  rw [neg_mul (f 0), mul_div_cancel₀ _ hp.ne']
  ring

/-- The measured determinant weight p, with equiprobable octet copies.
The total derivative vanishes despite a nonzero logical derivative. -/
theorem logical_edge {p : ℝ → ℝ} {v : ℝ}
    (d : HasDerivAt p v 0) (start : p 0 = 1/17) :
    HasDerivAt (fun t => h (p t) + h (1 - p t) + (1 - p t) * log 2)
        (log 8 * v) 0 ∧
    HasDerivAt (fun t => (1 - p t) * log 8) (-(log 8 * v)) 0 := by
  have dc : HasDerivAt (fun t => 1 - p t) (-v) 0 := d.const_sub 1
  have dh := (slope d (by rw [start]; norm_num)).add
    (slope dc (by simp only [start]; norm_num))
  have e : log (1 - p 0) = log 8 + log 2 + log (p 0) := by
    rw [show (1 - p 0) = 8 * 2 * p 0 by rw [start]; ring,
      log_mul (by norm_num) (by rw [start]; norm_num),
      log_mul (by norm_num) (by norm_num)]
  constructor
  · convert dh.add (dc.mul_const (log 2)) using 1
    simp only [e]
    ring
  · convert dc.mul_const (log 8) using 1
    ring

/-- x and y are the mean fractional diameter and cross-distance responses.
k is the mean sectional curvature change times squared reference radius. -/
theorem area_from_ranges (x y k a w : ℝ) (edge : y = x - k/12)
    (area : a = 2*x - k/3) (vol : w = 3*x - k/5) :
    a - 2*w/3 = 12/5*(y-x) := by
  linarith

/-- An independently increasing comparison at a flat reference has
the wrong sign even after allowing uncertainty in the geometric formula. -/
theorem lower_error (x y a s b e : ℝ) (gain : 0 < b) (order : x ≤ y) (remainder : |a - 12/5*(y-x)| ≤ e) :
    s - b*e ≤ |s + b*a| := by
  have ha : -e ≤ a := by linarith [(abs_le.mp remainder).1]
  have m := mul_le_mul_of_nonneg_left ha gain.le
  linarith [le_abs_self (s + b*a)]

/-- With a known positive coefficient and a nonzero logical slope, a
fixed-volume geometric response needs increasing relative diameters. -/
theorem required (s b x y : ℝ) (gain : 0 < b) (source : 0 < s)
    (balance : s + b*(12/5*(y-x)) = 0) : y < x := by
  by_contra! h
  have hpos := mul_nonneg gain.le
    (mul_nonneg (by norm_num : (0:ℝ) ≤ 12/5) (sub_nonneg.mpr h))
  linarith

/-- The squared dual area on a face is proportional to (1-p) at fixed
determinant. The relative derivative is independent of length units. -/
theorem dual_slope (area area' weight dp : ℝ)
    (reference : area^2 = weight * (1 - 1/17))
    (slope_sq : 2 * area * area' = -weight * dp) (pos : 0 < area) :
    area' = -(17/32) * area * dp := by
  apply mul_left_cancel₀ pos.ne'
  nlinarith [congrArg (fun t : ℝ => t * dp) reference]

/-- Positive common gain on all four projected faces. -/
theorem dual_cancellation (area area' η dp : ℝ)
    (cal : η * area = 32/17 * log 8)
    (slope_proj : area' = -(17/32) * area * dp) :
    log 8 * dp + η * area' = 0 := by
  rw [slope_proj]
  linear_combination -(17/32) * dp * cal

/-- At the isotropic point, fixed determinant means zero trace variation.
The four determinant-rate derivatives then sum to zero. -/
theorem sum_response (a b c d tr : ℝ) (volume : tr = 0)
    (directions : a + b + c + d = -(8/3) * tr) :
    log 8 * a + log 8 * b + log 8 * c + log 8 * d = 0 := by
  rw [volume, mul_zero] at directions
  linear_combination log 8 * directions

/-- Global support line of the invariant entropy, in nats. -/
theorem face_tangent (p H : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (entropy : H ≤ h p + h (1-p) + (1-p) * log 2) :
    H ≤ h (1/17) + h (16/17) + (16/17) * log 2 +
      (p - 1/17) * log 8 := by
  have tangent (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
      h x ≤ -x * log y + y - x := by
    rcases hx.eq_or_lt with rfl | he
    · simp [h, hy.le]
    have hn := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hy he)) he.le
    rw [log_div hy.ne' he.ne', mul_sub, mul_sub, mul_div_cancel₀ _ he.ne'] at hn
    unfold h
    linarith
  have a := tangent p (1/17) hp (by norm_num)
  have c := tangent (1-p) (16/17) (by linarith) (by norm_num)
  have e : log ((16:ℝ)/17) = log 8 + log 2 + log (1/17) := by
    rw [show (16:ℝ)/17 = 8*2*(1/17) by ring,
      log_mul (by norm_num) (by norm_num), log_mul (by norm_num) (by norm_num)]
  unfold h at a c entropy ⊢
  rw [e] at c ⊢
  linarith

/-- Each matched face satisfies a global ceiling. H is the logical
entropy. Its octet multiplicity has conditional entropy at most log 2.
The geometric input is the projected squared area at fixed determinant. -/
theorem face_ceiling (p H b : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (entropy : H ≤ h p + h (1-p) + (1-p) * log 2)
    (area_ratio : 16*b^2 = 17*(1-p)) :
    H + (32/17 * log 8) * b ≤
      h (1/17) + h (16/17) + (16/17) * log 2 + 32/17 * log 8 := by
  have slope := face_tangent p H hp hp' entropy
  have bnd : 32*(b-1) ≤ 1-17*p := by nlinarith [sq_nonneg (b-1)]
  linarith [mul_le_mul_of_nonneg_right bnd (log_nonneg (by norm_num : (1:ℝ) ≤ 8))]

assert_no_sorry face_ceiling

/-- Invert the averaged support line directly. x,y,z are the three
eigenvalues of the comparison Gram matrix. d is the observed mean entropy
change divided by log 8. The two squared volumes use the two metrics. -/
theorem entropy_volume (x y z p d v w : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (trace : p = 1 - 2*(x+y+z)/3)
    (averaged : d ≤ p - 1/17)
    (direct : 9*v^2 = 16*(x*y*z)) (dual : 9*w^2*(x*y*z) = 16) :
    9*v^2 ≤ 16*(8/17-d/2)^3 ∧ 16 ≤ 9*w^2*(8/17-d/2)^3 := by
  have pair (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
      0 ≤ (a-b)^2*(a+b+7*c) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have avg : x*y*z ≤ ((x+y+z)/3)^3 := by
    linarith only [pair x y z hx hy hz, pair y z x hy hz hx, pair z x y hz hx hy]
  have m := pow_le_pow_left₀ (by linarith : 0 ≤ (x+y+z)/3)
      (by linarith : (x+y+z)/3 ≤ 8/17-d/2) 3
  have bound := avg.trans m
  constructor
  · linarith
  · rw [← dual]
    exact mul_le_mul_of_nonneg_left bound
      (mul_nonneg (by norm_num) (sq_nonneg _))

assert_no_sorry face_tangent
assert_no_sorry entropy_volume


assert_no_sorry dual_slope
assert_no_sorry dual_cancellation
assert_no_sorry sum_response
assert_no_sorry logical_edge
assert_no_sorry area_from_ranges
assert_no_sorry lower_error
assert_no_sorry required

end ReciprocalSeam.ColourBalance
