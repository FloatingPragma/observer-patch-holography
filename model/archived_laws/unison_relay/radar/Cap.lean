import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Angular lags and clock imports on Relay

This conditional test places home 1 at the wall and its neighbour 5 at
the centre. The optical cap, angular locations, first-arrival sampling,
static pressure law and equality of proper periods are hypotheses.
The two censored travel times and the precedence of the cited journal
imports are the inputs to check against the experiment.
-/

namespace UnisonRelay.Radar.Cap

open Real

theorem sin72_sq : sin (2 * π / 5) ^ 2 = (5 + √5) / 8 := by
  rw [show 2 * π / 5 = 2 * (π / 5) by ring, sin_two_mul, cos_pi_div_five]
  have h := sin_sq_add_cos_sq (π / 5)
  rw [cos_pi_div_five] at h
  have root := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)
  have hs : sin (π / 5) ^ 2 = (5 - √5) / 8 := by nlinarith
  rw [mul_pow, mul_pow, hs]
  nlinarith [congrArg (fun t : ℝ => t * √5) root]

/-- For a cap of optical curvature radius a and wall radius a x, the
60° arrival by one period and 144° arrival after two periods give a
strict lower bound on the squared ratio of radii. -/
theorem from_arrivals {a x : ℝ} (ha : 0 < a) (hx : 0 < x) (top : x ≤ 1)
    (near : 2 * a * arcsin (x * sin (π / 6)) ≤ 1)
    (far : 2 < 2 * a * arcsin (x * sin (2 * π / 5))) :
    1 - x ^ 2 / 4 < (5 + √5) / 8 := by
  rw [sin_pi_div_six, ← div_eq_mul_one_div] at near
  have angle : 2 * arcsin (x / 2) < arcsin (x * sin (2 * π / 5)) := by
    apply lt_of_mul_lt_mul_left _ (show 0 ≤ 2 * a by linarith)
    linarith
  have h₀ := Real.arcsin_nonneg.mpr (show 0 ≤ x / 2 by linarith)
  have h := Real.sin_lt_sin_of_lt_of_le_pi_div_two
    (by linarith [Real.pi_pos]) (Real.arcsin_mem_Icc _).2 angle
  have up : x * sin (2 * π / 5) ≤ 1 := by
    nlinarith [mul_le_mul_of_nonneg_left (Real.sin_le_one (2 * π / 5)) hx.le]
  have lo : -1 ≤ x * sin (2 * π / 5) := by
    nlinarith [mul_le_mul_of_nonneg_left (Real.neg_one_le_sin (2 * π / 5)) hx.le]
  rw [sin_two_mul, sin_arcsin (by linarith) (by linarith), cos_arcsin,
    sin_arcsin lo up] at h
  have hlt : √(1 - (x / 2) ^ 2) < sin (2 * π / 5) := by
    apply lt_of_mul_lt_mul_left _ hx.le
    linarith
  have hsq := pow_lt_pow_left₀ hlt (Real.sqrt_nonneg _) (by decide : 2 ≠ 0)
  rw [Real.sq_sqrt (by nlinarith [sq_nonneg (x - 1), mul_le_mul_of_nonneg_left top hx.le]),
    sin72_sq] at hsq
  linarith

/-- y is the squared ratio of the wall radius to the curvature radius.
b is the cosine of the cap angle. -/
theorem cutoff {y b : ℝ} (lags : 1 - y / 4 < (5 + √5) / 8) (cap : b ^ 2 = 1 - y) :
    (3 - √5) / 2 < y ∧ b < 787 / 1000 := by
  have root : √5 < 2237 / 1000 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5), sq_nonneg (√5 - 2237 / 1000)]
  exact ⟨by linarith, by nlinarith [sq_nonneg (b - 787 / 1000)]⟩

/-- The pressure equation at the wall fixes q on its positive branch.
Equal proper periods then predict the centre-to-wall period ratio Z. -/
theorem period_floor {b q Z : ℝ} (hb : 0 ≤ b) (small : b < 787 / 1000)
    (hq : 0 < q) (wall : 1 = q * (2 * b + √(b ^ 2 + 3)))
    (period : Z = 1 + q * (1 - b)) :
    287 / 1000 < q ∧ 35 / 33 < Z ∧ 36 / 34 < Z := by
  have bound : √(b ^ 2 + 3) < 1903 / 1000 := by
    have sq : b ^ 2 < (787 / 1000 : ℝ) ^ 2 := pow_lt_pow_left₀ small hb (by decide)
    nlinarith [Real.sq_sqrt (show 0 ≤ b ^ 2 + 3 by nlinarith [sq_nonneg b]),
      sq_nonneg (√(b ^ 2 + 3) - 1903 / 1000)]
  have low : 287 / 1000 < q := by
    have base : 2 * b + √(b ^ 2 + 3) < 3477 / 1000 := by linarith
    linarith [mul_lt_mul_of_pos_left base hq]
  have gain : 1 + 287 / 1000 * (213 / 1000) < Z := by
    linarith [mul_lt_mul_of_pos_left (show 213 / 1000 < 1 - b by linarith) hq]
  exact ⟨low, by linarith, by linarith⟩

/-- Both clock bounds use only precedence and affine clock readings,
with arbitrary offsets. Write 1 is imported by 2, and 35 by 36. -/
theorem clock_bounds {a₁ a₅ b₁ b₅ : ℝ}
    (first₅ : a₅ + b₅ ≤ a₁ + 2 * b₁)
    (last₁ : a₁ + 35 * b₁ ≤ a₅ + 36 * b₅)
    (first₁ : a₁ + b₁ ≤ a₅ + 2 * b₅)
    (last₅ : a₅ + 35 * b₅ ≤ a₁ + 36 * b₁) :
    33 * b₁ ≤ 35 * b₅ ∧ 33 * b₅ ≤ 35 * b₁ :=
  ⟨by linarith, by linarith⟩

/-- Even the upper bound alone excludes this joint assignment. -/
theorem incompatible {a x b q Z b₁ b₅ : ℝ}
    (ha : 0 < a) (hx : 0 < x) (top : x ≤ 1)
    (near : 2 * a * arcsin (x * sin (π / 6)) ≤ 1)
    (far : 2 < 2 * a * arcsin (x * sin (2 * π / 5)))
    (hb : 0 ≤ b) (cap : b ^ 2 = 1 - x ^ 2)
    (hq : 0 < q) (wall : 1 = q * (2 * b + √(b ^ 2 + 3)))
    (period : Z = 1 + q * (1 - b)) (pos : 0 < b₁) (ratio : b₅ = Z * b₁)
    (imports : 33 * b₅ ≤ 35 * b₁) : False := by
  have small := (cutoff (from_arrivals ha hx top near far) cap).2
  have floorZ := (period_floor hb small hq wall period).2.1
  linarith [mul_lt_mul_of_pos_right floorZ pos]

/-- A separate test without a central clock calibration. In wall-period
units two radial legs of duration L give a route for the 144° signal.
Suppose copies use the same cone from the wall's first close at t to
the centre's second close at s, then back by the wall's third close. -/
theorem common_cone {D144 L t s : ℝ}
    (far : 2 < D144) (route : D144 ≤ 2 * L)
    (outward : t + L ≤ s) (inward : s + L ≤ t + 2) : False := by
  linarith

assert_no_sorry common_cone
assert_no_sorry sin72_sq
assert_no_sorry from_arrivals
assert_no_sorry cutoff
assert_no_sorry period_floor
assert_no_sorry clock_bounds
assert_no_sorry incompatible

end UnisonRelay.Radar.Cap
