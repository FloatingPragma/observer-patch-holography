import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the finite stationary comparison.
The Einstein branch, null first variation and metric surveys are hypotheses. -/
namespace ReciprocalSeam.OpticalContour
set_option autoImplicit false

/-- Each direction uses both endpoint bearings. A shift of the
    time coordinate cancels in their average. -/
theorem bearings (forward backward za zb shiftA shiftB : ℝ) :
    ((forward - shiftB + shiftA + zb - za) +
      (backward - shiftA + shiftB - za + zb))/2 =
    (forward + backward)/2 + (zb - za) := by ring

/-- D changes by minus the endpoint displacement. The cap curvature
    at fixed coordinates changes by its transverse Laplacian. -/
theorem gauge (d z f h lapz lapf : ℝ) :
    ((d-f)+(z+f)=d+z) ∧ ((h+lapf)-(lapz+lapf)=h-lapz) := by
  constructor <;> ring

/-- Correct the measured count for a difference of local rates.
    A common change of reference rate cancels. -/
theorem clock (s₁ s₂ n₁ n₂ l c : ℝ) :
    (2*s₁+4*l*n₁)-(2*s₂+4*l*n₂)-4*l*((n₁-c)-(n₂-c))=2*(s₁-s₂) := by
  ring

/-- Integrated end terms, with h = -h00 + tr + hzz. -/
theorem endTerms (div zz tt tr : ℝ) :
    (div+zz)-((tt+zz)+(-tt+tr+zz))/2 = -(tr/2-div) := by ring

/-- Flux and delay need only the longitudinal stress. Source currents
    cancel under reversal. The independent release sees the trace. -/
theorem twoFluxes (w p q j κ f b a : ℝ)
    (nullFlux : f-b = κ*((w+p+2*j)+(w+p-2*j))/2)
    (release : a = κ*(w+p+q)/2) :
    (f-b = κ*(w+p)) ∧ (2*a-(f-b)=κ*q) := by
  constructor <;> linarith

theorem positive (f b w p κ e : ℝ) (eq : f-b=κ*(w+p))
    (cost : |b+κ*p| ≤ e) (signal : e < κ*w) : 0 < f := by
  have h := (abs_le.mp cost).1
  linarith

/-- Pair an azimuth with its antipode before applying the distance bounds. -/
theorem opposite (s t : ℝ) (hs : s^2 ≤ t) (ht : t < 1) :
    let z := ((1-s)/(1-2*s+t)+(1+s)/(1+2*s+t))/2
    1/(1+t) ≤ z ∧ z ≤ 1/(1-t) := by
  have h₀ : 0 ≤ t := le_trans (sq_nonneg s) hs
  have hp : 0 < 1 + t := by linarith
  have hm : 0 < 1 - t := by linarith
  have hd : 0 < (1+t)^2-4*s^2 := by
    nlinarith [mul_pos hm hm]
  have ha : 0 < 1-2*s+t := by
    nlinarith [sq_nonneg (1-s), mul_pos hm hm, sq_nonneg (1+t-4*s)]
  have hb : 0 < 1+2*s+t := by
    nlinarith [sq_nonneg (1+s), mul_pos hm hm, sq_nonneg (1+t+4*s)]
  have h : ((1-s)/(1-2*s+t)+(1+s)/(1+2*s+t))/2 =
      (1+t-2*s^2)/((1+t)^2-4*s^2) := by
    rw [div_add_div _ _ ha.ne' hb.ne', div_div,
        div_eq_div_iff (mul_ne_zero (mul_ne_zero ha.ne' hb.ne') (by norm_num : (2:ℝ) ≠ 0)) hd.ne']
    ring
  dsimp
  rw [h]
  constructor
  · rw [div_le_div_iff₀ hp hd]
    nlinarith only [mul_nonneg (sq_nonneg s) hm.le]
  · rw [div_le_div_iff₀ hd hm]
    nlinarith only [mul_nonneg (sub_nonneg.mpr hs) hp.le]

/-- Finite range loses at most radius times projected separation over
    twice the squared clearance, given d^2=h^2+rho^2. -/
theorem capLoss (d h b : ℝ) (hh : 0 < h) (hd : h ≤ d) (hb : 0 ≤ b) :
    b / (d*(d+h)) ≤ b / (2*h^2) := by
  have pos : 0 < 2*h^2 := by nlinarith [mul_pos hh hh]
  have den : 2*h^2 ≤ d*(d+h) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hd) (show 0 ≤ d+2*h by linarith)]
  exact div_le_div_of_nonneg_left hb pos den

/-- Signed sums require a separate bound on the magnitude of the
    negative part. Positive and negative groups may differ in shape. -/
theorem signedBound (p n x y l u : ℝ) (hp : 0 ≤ p) (hn : 0 ≤ n)
    (hx : l ≤ x ∧ x ≤ u) (hy : l ≤ y ∧ y ≤ u) :
    p*l-n*u ≤ p*x-n*y ∧ p*x-n*y ≤ p*u-n*l := by
  exact ⟨sub_le_sub (mul_le_mul_of_nonneg_left hx.1 hp)
         (mul_le_mul_of_nonneg_left hy.2 hn),
         sub_le_sub (mul_le_mul_of_nonneg_left hx.2 hp)
         (mul_le_mul_of_nonneg_left hy.1 hn)⟩

assert_no_sorry bearings
assert_no_sorry gauge
assert_no_sorry clock
assert_no_sorry endTerms
assert_no_sorry twoFluxes
assert_no_sorry positive
assert_no_sorry opposite
assert_no_sorry capLoss
assert_no_sorry signedBound
end ReciprocalSeam.OpticalContour

namespace ReciprocalSeam.OpticalContour
set_option autoImplicit false

/-- Rationalization of the finite-distance loss. The dimensionless
    infinite-range contribution has numerator b and denominator q. -/
theorem finiteLoss (b q h d : ℝ) (h₀ : 0 < h) (hd : h ≤ d)
    (hq : 0 < q) (shape : d^2 = h^2 + q) :
    b/q - b/q*(h/d) = b/(d*(d+h)) := by
  have dp : 0 < d := h₀.trans_le hd
  have total := add_pos dp h₀
  have nonzero : d*(d+h) ≠ 0 := (mul_pos dp total).ne'
  rw [← mul_one_sub, eq_div_iff nonzero]
  have step : (1-h/d)*(d*(d+h)) = q := by
    rw [← mul_assoc, sub_mul, one_mul, div_mul_cancel₀ _ dp.ne']
    linarith
  rw [mul_assoc, step, div_mul_cancel₀ _ hq.ne']

/-- Pressure parallel to the beam need not vanish if the transverse
    integrated stress is already known to cancel. -/
theorem joint (f b p w κ a : ℝ) (optical : f-b=κ*(w+p))
    (release : a=κ*(w+p)/2) :
    f-b=2*a := by
  linarith

/-- For one reversal pair the finite-end loss bound averages exactly. -/
theorem lossAverage (r x d : ℝ) :
    (r*(r-x)/(2*d^2)+r*(r+x)/(2*d^2))/2 = r^2/(2*d^2) := by
  ring

/-- The paired time difference exceeds the differential clock correction. -/
theorem differential (u v i o j k : ℝ)
    (inner : u = 2*i+4*j) (outer : v=2*o+4*k)
    (margin : 2*(k-j)<i-o) : 0 < u-v := by
  linarith

assert_no_sorry finiteLoss
assert_no_sorry joint
assert_no_sorry lossAverage
assert_no_sorry differential
end ReciprocalSeam.OpticalContour

namespace ReciprocalSeam.OpticalContour
set_option autoImplicit false

/-- Three orthogonal corrected light fluxes and a closed release.
    No vanishing integrated pressure or assumption of isotropy enters. -/
theorem triad (κ w px py pz x y z a : ℝ)
    (hx : x = κ*(w+px)) (hy : y = κ*(w+py)) (hz : z = κ*(w+pz))
    (motion : 2*a = κ*(w+px+py+pz)) :
    x+y+z-2*a = 2*κ*w := by
  linarith

theorem triadBound (x y z a x' y' z' a' e f : ℝ)
    (hx : |x'-x| ≤ e) (hy : |y'-y| ≤ e) (hz : |z'-z| ≤ e)
    (ha : |a'-a| ≤ f) :
    |(x'+y'+z'-2*a')-(x+y+z-2*a)| ≤ 3*e+2*f := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hx
  obtain ⟨h₃,h₄⟩ := abs_le.mp hy
  obtain ⟨h₅,h₆⟩ := abs_le.mp hz
  obtain ⟨h₇,h₈⟩ := abs_le.mp ha
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry triad
assert_no_sorry triadBound
end ReciprocalSeam.OpticalContour

namespace ReciprocalSeam.OpticalContour
set_option autoImplicit false

/-- Conservative full-annulus angular margin, using the two signed groups.
    x,y are the mean dimensionless responses per unit mass in each group. -/
theorem annulus (x y j scale : ℝ)
    (hx : 4/5-16/450 ≤ x) (hy : y ≤ 4/3) (hs : 1 ≤ scale)
    (response : j=scale*(8165/249696*x-3065/249696*y)) :
    43/5000 < j := by
  have pos : 43/5000 < 8165/249696*x-3065/249696*y := by linarith
  rw [response]
  exact pos.trans_le (le_mul_of_one_le_left (by linarith) hs)

/-- Integration over the two-unit interval gives a one-way difference h.
    This implication uses only rational margins and the endpoint rate bound. -/
theorem annulusEcho (h rate : ℝ) (flight : 2*(43/5000) ≤ h)
    (limit : -(5615/124848)*12/(2*15^3) ≤ rate) :
    29/1000 < 2*h+64*rate := by
  linarith

assert_no_sorry annulus
assert_no_sorry annulusEcho
end ReciprocalSeam.OpticalContour
