import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One paired reading, conditional on the delivered settings and earlier outcomes.
The two marginals use opposite phases on one crossing. Their joint distribution
is otherwise arbitrary. The score, slopes and stake must be chosen before the
two signs are revealed. The lemmas prove the exact real inequalities, with no
claim about rounding, suitability of the hand model or the search for a score.
-/

namespace Shuttle.BalanceTest.Phase

set_option autoImplicit false

/-- The two components are in the detector basis. Negating the angle reverses
the sine coefficient and preserves the constant and cosine coefficients. -/
theorem marginal (u v : ℂ) (φ : ℝ) :
    ‖u + Complex.exp (φ * Complex.I) * v‖ ^ 2 =
      ‖u‖ ^ 2 + ‖v‖ ^ 2 +
      2 * (u.re * v.re + u.im * v.im) * Real.cos φ -
      2 * (u.re * v.im - u.im * v.re) * Real.sin φ := by
  have mag : ‖Complex.exp (φ * Complex.I) * v‖ = ‖v‖ := by
    rw [Complex.norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]
  have expand (w : ℂ) :
      ‖u + w‖ ^ 2 = ‖u‖ ^ 2 + ‖w‖ ^ 2 + 2 * (u.re * w.re + u.im * w.im) := by
    simp only [Complex.sq_norm, Complex.normSq_apply, Complex.add_re, Complex.add_im]
    ring
  rw [expand, mag, Complex.mul_re, Complex.mul_im, Complex.exp_ofReal_mul_I_re,
    Complex.exp_ofReal_mul_I_im]
  ring

/-- A linear functional of a unit phase is bounded by its Euclidean norm. -/
theorem unitBound (x y c s : ℝ) (h : c ^ 2 + s ^ 2 = 1) :
    x * c + y * s ≤ Real.sqrt (x ^ 2 + y ^ 2) := by
  apply Real.le_sqrt_of_sq_le
  calc
    _ ≤ (x * c + y * s) ^ 2 + (x * s - y * c) ^ 2 :=
      le_add_of_nonneg_right (sq_nonneg _)
    _ = (x ^ 2 + y ^ 2) * (c ^ 2 + s ^ 2) := by ring
    _ = _ := by rw [h, mul_one]

/-- The denominator before padding in phase.py, for rows (b,c) and (e,f).
The sign of the reverse sine term is already included in the second row. -/
noncomputable def support (k x y a b c d e f : ℝ) : ℝ :=
  k + x * a + y * d + Real.sqrt ((x * b + y * e) ^ 2 + (x * c + y * f) ^ 2)

theorem supportBound (k x y a b c d e f φ : ℝ) :
    k + x * (a + b * Real.cos φ + c * Real.sin φ) +
        y * (d + e * Real.cos φ + f * Real.sin φ) ≤ support k x y a b c d e f := by
  unfold support
  linarith only [unitBound (x * b + y * e) (x * c + y * f)
    (Real.cos φ) (Real.sin φ) (Real.cos_sq_add_sin_sq φ)]

/-- Affine scores with the corner offset of phase.py are nonnegative on
every possible reading. A stake in [0,1] retains this property. -/
theorem factorNonneg (x y i j m r : ℝ)
    (hi : i = 0 ∨ i = 1) (hj : j = 0 ∨ j = 1)
    (hm : 0 < m) (hr : 0 ≤ r) (hr' : r ≤ 1) :
    0 ≤ 1 - r + r * ((-(min x 0 + min y 0) + x * i + y * j) / m) := by
  have term (a b : ℝ) (hb : b = 0 ∨ b = 1) : min a 0 ≤ a * b := by
    rcases hb with h|h
    · rw [h, mul_zero]
      exact min_le_right _ _
    · rw [h, mul_one]
      exact min_le_left _ _
  apply add_nonneg (sub_nonneg.mpr hr')
  apply mul_nonneg hr
  apply div_nonneg _ hm.le
  linarith only [term x i hi, term y j hj]

/-- Corner order 00, 01, 10, 11. The conditional expectation uses only
the two marginals, even if the signs are dependent. Any positive upper
bound on support can be used, including a larger padded value. -/
theorem pairBound (w₀₀ w₀₁ w₁₀ w₁₁ k x y a b c d e f φ m r : ℝ)
    (total : w₀₀ + w₀₁ + w₁₀ + w₁₁ = 1)
    (left : w₁₀ + w₁₁ = a + b * Real.cos φ + c * Real.sin φ)
    (right : w₀₁ + w₁₁ = d + e * Real.cos φ + f * Real.sin φ)
    (bound : support k x y a b c d e f ≤ m) (hm : 0 < m) (hr : 0 ≤ r) :
    w₀₀ * (1 - r + r * (k / m)) +
    w₀₁ * (1 - r + r * ((k + y) / m)) +
    w₁₀ * (1 - r + r * ((k + x) / m)) +
    w₁₁ * (1 - r + r * ((k + x + y) / m)) ≤ 1 := by
  calc
    _ = (w₀₀ + w₀₁ + w₁₀ + w₁₁) * (1 - r) +
        r * (((w₀₀ + w₀₁ + w₁₀ + w₁₁) * k + x * (w₁₀ + w₁₁) +
          y * (w₀₁ + w₁₁)) / m) := by ring
    _ ≤ 1 := by
      rw [total, one_mul, one_mul, left, right]
      have h := (div_le_one hm).mpr ((supportBound k x y a b c d e f φ).trans bound)
      linarith only [mul_le_mul_of_nonneg_left h hr]

/-- With a separate phase on each reading the individual intervals still
hold. They follow from the direct and reverse triangle inequalities. -/
theorem separateInterval (u v : ℂ) (φ : ℝ) :
    (‖u‖ - ‖v‖) ^ 2 ≤ ‖u + Complex.exp (φ * Complex.I) * v‖ ^ 2 ∧
    ‖u + Complex.exp (φ * Complex.I) * v‖ ^ 2 ≤ (‖u‖ + ‖v‖) ^ 2 := by
  let w := Complex.exp (φ * Complex.I) * v
  have mag : ‖w‖ = ‖v‖ := by
    unfold w
    rw [Complex.norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]
  have lo := abs_norm_sub_norm_le u (-w)
  rw [norm_neg, sub_neg_eq_add, mag] at lo
  have hi := norm_add_le u w
  rw [mag] at hi
  constructor
  · rw [← sq_abs (‖u‖ - ‖v‖)]
    exact pow_le_pow_left₀ (abs_nonneg _) lo 2
  · exact pow_le_pow_left₀ (norm_nonneg _) hi 2

/-- For a single sign, clip the nominal success probability p to the
admitted interval. At every true probability t in it, the conditional
mean of the nominal-to-clipped likelihood ratio is at most one.
Multiplication of two such factors requires a conditional sign law. -/
theorem clippedBound (p q t lo hi : ℝ) (hl : lo ≤ t) (hh : t ≤ hi)
    (clip : q = min hi (max lo p)) (hq : 0 < q) (hq' : q < 1) :
    t * (p / q) + (1 - t) * ((1 - p) / (1 - q)) ≤ 1 := by
  have sign : (p - q) * (t - q) ≤ 0 := by
    rw [clip]
    rcases le_total p lo with h|h
    · rw [max_eq_left h, min_eq_right (hl.trans hh)]
      exact mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h) (sub_nonneg.mpr hl)
    · rw [max_eq_right h]
      rcases le_total hi p with k|k
      · rw [min_eq_left k]
        exact mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr k) (sub_nonpos.mpr hh)
      · rw [min_eq_right k, sub_self, zero_mul]
  have hq1 := sub_pos.mpr hq'
  calc
    _ = 1 + ((p - q) * (t - q)) / (q * (1 - q)) := by
      field_simp
      ring
    _ ≤ 1 := add_le_of_nonpos_right (div_nonpos_of_nonpos_of_nonneg
      sign (mul_pos hq hq1).le)

/-- For the actual four stored scores even a departure from affinity is
allowed. The extra coefficient multiplies only the probability of 11.
This is the residual correction used by test_phase.py. -/
theorem cornerBound (w₀₀ w₀₁ w₁₀ w₁₁ F G H K a b c d e f φ : ℝ)
    (total : w₀₀ + w₀₁ + w₁₀ + w₁₁ = 1)
    (both : 0 ≤ w₁₁) (both' : w₁₁ ≤ 1)
    (left : w₁₀ + w₁₁ = a + b * Real.cos φ + c * Real.sin φ)
    (right : w₀₁ + w₁₁ = d + e * Real.cos φ + f * Real.sin φ)
    (bound : support F (H - F) (G - F) a b c d e f + max 0 (K - H - G + F) ≤ 1) :
    w₀₀ * F + w₀₁ * G + w₁₀ * H + w₁₁ * K ≤ 1 := by
  have extra : (K - H - G + F) * w₁₁ ≤ max 0 (K - H - G + F) := by
    calc
      _ ≤ max 0 (K - H - G + F) * w₁₁ :=
        mul_le_mul_of_nonneg_right (le_max_right _ _) both
      _ ≤ _ := mul_le_of_le_one_right (le_max_left _ _) both'
  calc
    _ = (w₀₀ + w₀₁ + w₁₀ + w₁₁) * F + (H - F) * (w₁₀ + w₁₁) +
          (G - F) * (w₀₁ + w₁₁) + (K - H - G + F) * w₁₁ := by ring
    _ ≤ _ := by
      rw [total, one_mul, left, right]
      exact (add_le_add (supportBound F (H - F) (G - F) a b c d e f φ) extra).trans bound

private theorem lineBound (a b lo hi x : ℝ) (hl : lo ≤ x) (hh : x ≤ hi)
    (l : a + b * lo ≤ 1) (h : a + b * hi ≤ 1) : a + b * x ≤ 1 := by
  rcases le_total 0 b with hb|hb
  · exact (add_le_add_right (mul_le_mul_of_nonneg_left hh hb) _).trans h
  · exact (add_le_add_right (mul_le_mul_of_nonpos_left hl hb) _).trans l

/-- Expected score for conditionally independent signs of means p and q. -/
def independent (F G H K p q : ℝ) : ℝ :=
  F * (1 - p) * (1 - q) + G * (1 - p) * q + H * p * (1 - q) + K * p * q

/-- The four outward-rounded endpoint checks suffice for every pair of
phases in the independent-sign test, including zero-width intervals. -/
theorem rectangleBound (F G H K p q l r u v : ℝ)
    (hl : l ≤ p) (hr : p ≤ r) (hu : u ≤ q) (hv : q ≤ v)
    (lu : independent F G H K l u ≤ 1) (lv : independent F G H K l v ≤ 1)
    (ru : independent F G H K r u ≤ 1) (rv : independent F G H K r v ≤ 1) :
    independent F G H K p q ≤ 1 := by
  have row (y : ℝ) (L : independent F G H K l y ≤ 1)
      (R : independent F G H K r y ≤ 1) : independent F G H K p y ≤ 1 := by
    have h (x : ℝ) : independent F G H K x y =
        F * (1 - y) + G * y + ((H - F) * (1 - y) + (K - G) * y) * x := by
      unfold independent
      ring
    rw [h] at L R ⊢
    exact lineBound _ _ l r p hl hr L R
  have h (y : ℝ) : independent F G H K p y =
      F * (1 - p) + H * p + ((G - F) * (1 - p) + (K - H) * p) * y := by
    unfold independent
    ring
  have U := row u lu ru
  have V := row v lv rv
  rw [h] at U V ⊢
  exact lineBound _ _ u v q hu hv U V

assert_no_sorry marginal
assert_no_sorry unitBound
assert_no_sorry supportBound
assert_no_sorry factorNonneg
assert_no_sorry pairBound
assert_no_sorry separateInterval
assert_no_sorry clippedBound
assert_no_sorry cornerBound
assert_no_sorry rectangleBound

#print axioms marginal
#print axioms supportBound
#print axioms factorNonneg
#print axioms pairBound
#print axioms separateInterval
#print axioms clippedBound
#print axioms cornerBound
#print axioms rectangleBound

end Shuttle.BalanceTest.Phase
