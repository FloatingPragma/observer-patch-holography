import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The finite certificate from the two integrated action bounds. The
coasting metric, time and area dictionary, and integration of the clipped
pointwise inequality are inputs, detailed in README.md. -/

namespace Thread.CoastingWeight
open Real
noncomputable section

def excess (x : ℝ) := x - 1/x - 2*log x

/-- The lower calibration on the reciprocal cost puts each clipping
point inside its integration interval, which has radius ratio r. -/
theorem inside {r l u : ℝ} (hl : 0 < l) (hu : 75 ≤ u)
    (h : 0.06147*u ≤ (r-1)/l) : max 1 (1.443*l) ≤ r := by
  have t := (le_div_iff₀ hl).mp h
  apply max_le <;> nlinarith

/-- Pointwise lower bound when the rescaled integrand has a floor ≥ 1. -/
theorem floor_cost {w f : ℝ} (hw : f ≤ w) (hf : 1 ≤ f) :
    f + 1/f ≤ w + 1/w := by
  have hx : 0 < f := by linarith
  have hy := hx.trans_le hw
  have h : 1 ≤ w*f := by nlinarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hw) (sub_nonneg.mpr h)]

/-- Replacing the two positive clipping points by their geometric mean
can only decrease their combined integrated cost. -/
theorem average {P T G : ℝ} (hp : 1 ≤ P) (ht : 1 ≤ T)
    (hg : 0 < G) (h : G^2 = P*T) :
    2*excess G ≤ excess P + excess T := by
  have p : 0 < P := by linarith
  have t : 0 < T := by linarith
  have hs : 2*G ≤ P+T := by
    apply le_of_mul_le_mul_left _ p
    nlinarith [sq_nonneg (G-P)]
  have hd : 0 ≤ 1-1/(P*T) := by
    have : 1 ≤ P*T := by nlinarith
    exact sub_nonneg.mpr (one_div_le_one_div_of_le (by norm_num) this |>.trans (by norm_num))
  have hi : 1/P+1/T = (P+T)/(P*T) := by field_simp; ring
  have hj : 2*(1/G) = 2*G/(P*T) := by rw [← h]; field_simp
  have hl : 2 * log G = log P + log T := by
    simpa using (log_pow G 2).symm.trans (congrArg log h |>.trans (log_mul p.ne' t.ne'))
  unfold excess
  rw [div_eq_mul_one_div (P+T)] at hi
  rw [div_eq_mul_one_div (2*G)] at hj
  nlinarith only [hi, hj, hl, mul_nonneg (sub_nonneg.mpr hs) hd]

theorem increase {B G : ℝ} (hb : 2 ≤ B) (hg : B ≤ G) :
    excess B ≤ excess G := by
  have b : 0 < B := by linarith
  have g := b.trans_le hg
  have h := log_le_sub_one_of_pos (div_pos g b)
  rw [Real.log_div g.ne' b.ne'] at h
  have hh : 2 * (G / B - 1) ≤ G - B := by
    apply le_of_mul_le_mul_right _ b
    rw [mul_assoc, sub_mul, div_mul_cancel₀ _ b.ne']
    nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hg)]
  unfold excess
  linarith [one_div_le_one_div_of_le b hg]

/-- Rational lower bound on -2 log(0.03486), with no numerical logarithm. -/
theorem log_bound : (6.71263 : ℝ) ≤ -2*log 0.03486 := by
  have h := log_le_log (show (0:ℝ) < 2^5*0.03486 by norm_num)
    (show (2:ℝ)^5*0.03486 ≤ 1.0017096^64 by norm_num)
  rw [Real.log_mul (by norm_num) (by norm_num), log_pow, log_pow] at h
  norm_num at h
  linarith [log_two_gt_d9, log_le_sub_one_of_pos (show (0:ℝ) < 1.0017096 by norm_num)]

def c : ℝ := 0.1365708
def z : ℝ := 0.03486
def a : ℝ := 1.443
def slope : ℝ := (a+1/a)*0.061472

/-- Shift the quartic by 98.55. All coefficients are rational. -/
theorem polynomial {u : ℝ} (hu : 75 ≤ u) :
    z+1/z < (z*((c*u)^2+2)+6.71263-slope*u)*((c*u)^2+1.99) := by
  obtain ⟨v, hv⟩ : ∃ v, u = v+98.55 := ⟨u-98.55, by ring⟩
  have hv' : -24 ≤ v := by linarith
  rw [hv]
  unfold z slope a c
  have h0 := mul_nonneg (show 0 ≤ v+24 by linarith) (sq_nonneg v)
  have h1 := sq_nonneg (v+1)
  have h2 := sq_nonneg (v-1)
  have h3 := sq_nonneg v
  have h4 := sq_nonneg (v^2)
  linarith only [h0, h1, h2, h3, h4]

/-- y is the square root of the total radius ratio. -/
theorem too_large {u y : ℝ} (hu : 75 ≤ u) (hy : 1 ≤ y)
    (flight : (c*u)^2+2 ≤ y+1/y) :
    slope*u < excess (z*y) + 2*log y := by
  have yp : 0 < y := by linarith
  have zp : 0 < z := by unfold z; norm_num
  have hy' : 100 ≤ y := by
    have h : 100 ≤ (c*u)^2 := by unfold c; nlinarith
    linarith [one_div_le_one_div_of_le zero_lt_one hy]
  have h : (c*u)^2+1.99 ≤ y := by
    linarith [one_div_le_one_div_of_le (by norm_num) hy']
  have pos : 0 < (c*u)^2+1.99 := by positivity
  have p := (div_lt_iff₀ pos).mpr (polynomial hu)
  have r := div_le_div_of_nonneg_left (show 0 ≤ z+1/z by positivity) pos h
  have q : (z+1/z)/y = z*(1/y)+1/(z*y) := by field_simp
  have s : (6.71263 : ℝ) ≤ -2*log z := log_bound
  unfold excess
  rw [Real.log_mul zp.ne' yp.ne']
  linarith only [p, r, q, s, mul_le_mul_of_nonneg_left flight zp.le]

/-- The two response budgets require greater than (a/z)^2 variation.
P,T are the two clipped endpoints and K the essential weight ratio. -/
theorem variation {u y P T K : ℝ} (hu : 75 ≤ u) (hy : 1 ≤ y)
    (flight : (c*u)^2+2 ≤ y+1/y)
    (hp : 1 ≤ P) (ht : 1 ≤ T) (product : (a*y)^2 ≤ K*(P*T))
    (budgets : excess P + excess T + 4*log y ≤ 2*slope*u) :
    (a/z)^2 < K := by
  by_contra! hk
  have yp : 0 < y := by linarith
  have pt : 0 < P*T := by nlinarith
  have zp : 0 < z := by unfold z; norm_num
  have hb : 2 ≤ z*y := by
    have h : 100 ≤ (c*u)^2 := by unfold c; nlinarith
    have : 100 ≤ y := by linarith [one_div_le_one_div_of_le zero_lt_one hy]
    unfold z
    linarith
  have h : (z*y)^2 ≤ P*T := by
    have e : (a*y)^2 = (a/z)^2*(z*y)^2 := by field_simp
    have ha : 0 < (a/z)^2 := by unfold a; positivity
    apply le_of_mul_le_mul_left _ ha
    rw [← e]
    exact product.trans (mul_le_mul_of_nonneg_right hk pt.le)
  have hh : z*y ≤ √(P*T) := by nlinarith [sq_sqrt pt.le, sqrt_nonneg (P*T)]
  linarith only [too_large hu hy flight, increase hb hh,
    average hp ht (sqrt_pos.mpr pt) (sq_sqrt pt.le), budgets]

assert_no_sorry variation
assert_no_sorry floor_cost
assert_no_sorry inside
end
end Thread.CoastingWeight
