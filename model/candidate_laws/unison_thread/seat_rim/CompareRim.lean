import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A calibrated sign at 294 and a sign at 0. The assumptions specify their
joint sampling law and the separate area survey. All probabilities here
are preparation weights. Finite sample frequencies may differ.
-/

namespace Thread.CompareRim

noncomputable section

/-- Probability of a positive sign given its mean. -/
def pos (d : ℝ) : ℝ := (1 + d) / 2

/-- Two independent binary signs with means d and e agree on ++ or --. -/
def agree (d e : ℝ) : ℝ := pos d * pos e + (1 - pos d) * (1 - pos e)

/-- Conditional on a gate of probability q at 294, the signs have means
d and e. When the gate is shut the independent fair bit is the score. -/
def comparison (q d e : ℝ) : ℝ := q * agree d e + (1 - q) / 2

theorem product (q d e : ℝ) : 2 * comparison q d e - 1 = q * d * e := by
  unfold comparison agree pos
  ring

theorem contrast {q d y : ℝ} (law : y = comparison q d d) :
    2 * y - 1 = q * d ^ 2 := by
  rw [law, product]
  ring

theorem orthogonal {q d y : ℝ} (law : y = comparison q d 0) :
    y = 1 / 2 := by
  rw [law]
  linarith [product q d 0]

/-- For a pair of four-outcome settings with weights (a,a,b,b) and
(b,b,a,a), every term in their square-root overlap is the same. -/
def affinity (a b : ℝ) : ℝ := 4 * Real.sqrt (a * b)

/-- The angle is the separation of the two settings. The equal-weight
centre lies halfway between them, so a centre-to-end angle differs. -/
theorem rod {d a b : ℝ} (lo : -1 ≤ d) (hi : d ≤ 1)
    (ha : a = (1 + d) / 4) (hb : b = (1 - d) / 4) :
    2 * a + 2 * b = 1 ∧ 2 * a - 2 * b = d ∧
    1 - affinity a b ^ 2 = d ^ 2 := by
  have hp : 0 ≤ a * b := mul_nonneg (by linarith) (by linarith)
  refine ⟨by linarith, by linarith, ?_⟩
  unfold affinity
  rw [mul_pow, Real.sq_sqrt hp, ha, hb]
  ring

/-- Half the trials use agreement at the sample. The other half use
disagreement at the matched reference. -/
def flag (y y₀ : ℝ) : ℝ := y / 2 + (1 - y₀) / 2

theorem centered {q d q₀ d₀ y y₀ : ℝ}
    (test : y = comparison q d d) (ref : y₀ = comparison q₀ d₀ d₀) :
    flag y y₀ = 1 / 2 + (q * d ^ 2 - q₀ * d₀ ^ 2) / 4 := by
  unfold flag
  linarith [contrast test, contrast ref]

theorem reference (y : ℝ) : flag y y = 1 / 2 := by
  unfold flag
  ring

/-- The flag leaves four completions open at 258. An unflagged report
fixes the answer. Count this register alone. -/
def openness (f : ℝ) := f * Real.log 4 + (1 - f) * Real.log 1

def price (L : ℝ) := Real.log 4 / (64 * Real.pi * L ^ 2)

/-- The area hypotheses refer to a separate Fisher-length calibration
with the full angular separation as the survey radius. -/
theorem affine {q d q₀ d₀ y y₀ L A A₀ K K₀ : ℝ} (scale : 0 < L)
    (test : y = comparison q d d) (ref : y₀ = comparison q₀ d₀ d₀)
    (survey : A = 16 * Real.pi * L ^ 2 * (q * d ^ 2))
    (base : A₀ = 16 * Real.pi * L ^ 2 * (q₀ * d₀ ^ 2))
    (count : K = openness (flag y y₀)) (initial : K₀ = openness (flag y₀ y₀)) :
    K - K₀ = price L * (A - A₀) := by
  rw [count, initial, centered test ref, reference, survey, base]
  unfold openness price
  rw [Real.log_one]
  have hp := Real.pi_pos
  field_simp
  ring

/-- Send an independently uniform four-way answer when the flag is
down. The probabilities at the reference equal the five completion
multiplicities 4,1,1,1,1 divided by their sum. -/
theorem full (y : ℝ) :
    flag y y = 4 / 8 ∧ (1 - flag y y) / 4 = 1 / 8 := by
  rw [reference]
  constructor <;> ring

/-- Inside observes the flag or one of the four equally likely answers. -/
def entropy (f : ℝ) := -f * Real.log f - (1 - f) * Real.log ((1 - f) / 4)

theorem stock {f : ℝ} (lo : 0 < f) (hi : f < 1) :
    entropy f + openness f ≤ Real.log 8 := by
  have small : ∀ x : ℝ, 0 < x →
      x * (Real.log (1 / 2) - Real.log x) ≤ 1 / 2 - x := by
    intro x hx
    have aux := Real.log_le_sub_one_of_pos
      (show 0 < (1 / 2) / x by positivity)
    rw [Real.log_div (by norm_num) hx.ne'] at aux
    apply (mul_le_mul_of_nonneg_left aux hx.le).trans
    rw [mul_sub, mul_one, mul_div_cancel₀ _ hx.ne']
  have g : 0 < 1 - f := by linarith
  have h8 : Real.log 8 = Real.log 4 - Real.log (1 / 2) := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  unfold entropy openness
  rw [Real.log_one, Real.log_div g.ne' (by norm_num), h8]
  linarith [small f lo, small (1-f) g]

theorem saturated : entropy (1 / 2) + openness (1 / 2) = Real.log 8 := by
  have h8 : Real.log 8 = Real.log 4 - Real.log (1 / 2) := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  unfold entropy openness
  rw [Real.log_one, show (1 : ℝ) - 1 / 2 = 1 / 2 by norm_num,
    Real.log_div (show (1 : ℝ) / 2 ≠ 0 by norm_num) (by norm_num), h8]
  ring

/-- Translate the stock ceiling at this one reference. Proper volume,
the calibration of physical areas, and the coverage of variations need
independent hypotheses. -/
theorem ceiling {K K₀ A A₀ S S₀ L : ℝ}
    (cost : K - K₀ = price L * (A - A₀))
    (bound : S + K ≤ Real.log 8) (sat : S₀ + K₀ = Real.log 8) :
    S + price L * A ≤ S₀ + price L * A₀ := by
  rw [mul_sub] at cost
  linarith

assert_no_sorry product
assert_no_sorry contrast
assert_no_sorry orthogonal
assert_no_sorry rod
assert_no_sorry centered
assert_no_sorry reference
assert_no_sorry affine
assert_no_sorry full
assert_no_sorry stock
assert_no_sorry saturated
assert_no_sorry ceiling

end

end Thread.CompareRim
