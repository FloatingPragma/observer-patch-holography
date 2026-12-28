import Mathlib

/-! A rate bound for a two-spin allowed current and a finite detector comparison.
Quantities v,g are the summed squared vector and axial coefficients; t is their
real interference. Absolute current normalisation is carried in n. -/
namespace OPH.BetaParity

/-- Sharp uniform coefficient k=2/sqrt(3). The right-hand inequality is
Cauchy-Schwarz applied to (3g-v,2 sqrt(3)t) and (1,1/sqrt(3)).
The square bound is proved here with no division by v or g. -/
theorem minority_bound {v g t : ℝ} (gram : t^2 ≤ v*g) :
    3*(3*g-v+2*t)^2 ≤ 4*(v+3*g)^2 := by
  nlinarith only [sq_nonneg (3*g-v-6*t), gram]

theorem sharp_current_bound {vL gL tL vR gR tR n a A ε δ k : ℝ}
    (n_pos : 0 < n) (a_rate : a*n = vL+vR-gL-gR)
    (asymmetry : A*n ≤ -2*(gL+tL) + 2*(gR+tR) + δ*n)
    (left_square : 0 ≤ vL + 2*tL + gL)
    (right_gram : tR^2 ≤ vR*gR) (right_norm : 0 ≤ vR+3*gR)
    (fraction : vR+3*gR ≤ ε*n) (k_pos : 0 ≤ k) (coefficient : 3*k^2 = 4) :
    A ≤ a + k*ε + δ := by
  have right := minority_bound right_gram
  have rhs : 0 ≤ k*(vR+3*gR) := mul_nonneg k_pos right_norm
  have squares : (3*gR-vR+2*tR)^2 ≤ (k*(vR+3*gR))^2 := by
    rw [mul_pow]
    nlinarith only [right, congrArg (fun x : ℝ => x*(vR+3*gR)^2) coefficient]
  have linear : 3*gR-vR+2*tR ≤ k*(vR+3*gR) := by
    by_contra! h
    nlinarith only [sq_lt_sq' (by linarith : -(3*gR-vR+2*tR) < k*(vR+3*gR)) h,
      squares]
  have bounded := mul_le_mul_of_nonneg_left fraction k_pos
  apply (mul_le_mul_iff_left₀ n_pos).mp
  nlinarith only [a_rate, asymmetry, left_square, linear, bounded]

/-- Two finite directional bins of opposite sign in one clock window.
Their mean response is independently bounded away from zero by the
common normalized current and open phase space. -/
theorem decay_and_direction {forward backward base projection A : ℝ}
    (on : 0 < base) (polarized : 0 < projection) (odd : A < 0)
    (sum : forward + backward = 2*base)
    (difference : forward-backward = 2*base*projection*A) :
    0 < forward+backward ∧ forward < backward := by
  have hd : 2*base*projection*A < 0 := mul_neg_of_pos_of_neg
    (mul_pos (mul_pos (by norm_num : (0 : ℝ) < 2) on) polarized) odd
  constructor <;> linarith

/-- Arbitrary positive flux per spin setting and gain per analyser cancel
from the sign of the four-count contrast within one polar launch. -/
theorem detector_cross {f g p m x y z w : ℝ} :
    (f*p*x)*(g*m*w) - (f*m*y)*(g*p*z) = (f*g*p*m)*(x*w-y*z) := by ring

end OPH.BetaParity
