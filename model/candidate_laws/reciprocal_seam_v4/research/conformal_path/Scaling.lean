import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Finite ingredients of the colour-scaling argument. The analytic
commutator and vacuum estimates are hypotheses of these inequalities. -/
namespace ReciprocalSeamV4.Scaling

/-- The Gaussian regulator changes each singular oscillator energy by
at most half of its regulator frequency, including at zero. -/
theorem trial (w r m : ℝ) (hw : 0 ≤ w) (hm : 0 ≤ m) (hr : 0 < r)
    (freq : r^2 = w^2 + m^2) :
    w/2 ≤ (r+w^2/r)/4 ∧ (r+w^2/r)/4 ≤ w/2+m/2 := by
  have hsq : 0 ≤ (r-w)^2 := sq_nonneg _
  have h1 : m ≤ r := by nlinarith [sq_nonneg w]
  have h2 : w ≤ r := by nlinarith [sq_nonneg m]
  have mul : (w^2/r)*r = w^2 := div_mul_cancel₀ _ (ne_of_gt hr)
  constructor
  · apply (mul_le_mul_iff_left₀ hr).mp
    nlinarith
  · apply (mul_le_mul_iff_left₀ hr).mp
    nlinarith [mul_le_mul_of_nonneg_left h1 hm, mul_le_mul_of_nonneg_left h2 hw]

/-- The two norm sums and the commutator trace bound the total defect.
This records the subtraction of the extensive zero-point energy. -/
theorem defect (a b comm energy budget edge error : ℝ)
    (a_bound : a ≤ 2*energy+error) (b_bound : b ≤ a)
    (lower : 4*budget-edge ≤ comm) (upper : energy ≤ budget+error) :
    a+b-comm ≤ 6*error+edge := by linarith

/-- Two uses of the approximate annihilator leave half the
commutator, up to the three specified scalar errors. -/
theorem ordered (left right d c s f e₁ e₂ e₃ : ℂ)
    (bra : d = left+e₁) (ket : d = -right+e₂)
    (bracket : left-right = -s*c*f+e₃) :
    d + (s*c/2)*f = (e₁+e₂+e₃)/2 := by
  linear_combination (bra + ket + bracket) / 2

/-- The family of normalized colour-square readings violates every
fixed one-lag ceiling below one when the relative lag is small. -/
theorem lag {u q : ℝ} (bound : 8*u < 1-q) :
    q < (1-u)^8 := by
  have h : 1-4*u ≤ (1-u)^4 := by
    have cert : 0 ≤ u^2 * ((u-2)^2+2) :=
      mul_nonneg (sq_nonneg _) (by linarith [sq_nonneg (u-2)])
    linarith
  nlinarith [sq_nonneg ((1-u)^4-1)]

/-- One empirical spectral weight suffices for a lower bound when the
remaining terms have the spectral positivity sign. -/
theorem lag_interval (first remainder weight lower upper : ℝ)
    (hw : 0 ≤ weight) (h1 : lower ≤ first) (h2 : first ≤ upper)
    (hr : 0 ≤ remainder) (hu : remainder ≤ (1-weight)*upper) :
    weight*lower ≤ weight*first+remainder ∧ weight*first+remainder ≤ upper := by
  constructor
  · linarith [mul_le_mul_of_nonneg_left h1 hw]
  · linarith [mul_le_mul_of_nonneg_left h2 hw]

theorem three_readings :
    ((1:ℚ)/16)^2=1/256 ∧ ((1:ℚ)/16)^2*(1/81)=1/20736 := by norm_num

/-- A fractional linear clock change acts on any pair of records
by a common determinant in homogeneous coordinates. -/
theorem difference (a b c d x y : ℝ) :
    (a*x+b)*(c*y+d)-(a*y+b)*(c*x+d) = (a*d-b*c)*(x-y) := by ring

/-- Cross multiplication cancels the four clock denominators.
The common determinant and nonvanishing denominators are the domain
conditions for interpreting the identity as equality of ratios. -/
theorem four_markers (x y z w i j k l a b c d r : ℝ)
    (h1 : (j-i)*a*b = r*(y-x))
    (h2 : (l-k)*c*d = r*(w-z))
    (h3 : (k-i)*a*c = r*(z-x))
    (h4 : (l-j)*b*d = r*(w-y)) :
    ((j-i)*(l-k)*(z-x)*(w-y) - (k-i)*(l-j)*(y-x)*(w-z))*(a*b*c*d) = 0 := by
  calc
    _ = ((j-i)*a*b)*((l-k)*c*d)*(z-x)*(w-y) -
        ((k-i)*a*c)*((l-j)*b*d)*(y-x)*(w-z) := by ring
    _ = 0 := by rw [h1,h2,h3,h4]; ring

/-- The position-dependent terms cancel in the two radial generators. -/
theorem two_balls (r s x : ℝ) (hr : r ≠ 0) (hs : s ≠ 0) :
    r*(r-x^2/r)-s*(s-x^2/s) = r^2-s^2 := by
  rw [mul_sub, mul_div_cancel₀ _ hr, mul_sub, mul_div_cancel₀ _ hs]
  ring

assert_no_sorry difference
assert_no_sorry four_markers
assert_no_sorry two_balls
assert_no_sorry trial
assert_no_sorry defect
assert_no_sorry ordered
assert_no_sorry lag
assert_no_sorry lag_interval
assert_no_sorry three_readings
end ReciprocalSeamV4.Scaling
