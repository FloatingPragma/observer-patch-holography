import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite parts of the turning-light calculation. This file does not
assume the weights or samples are realized by a physical instrument. -/

namespace ReciprocalSeam.TurningLight

/-- The pointwise kernel after the substitution
b² = q² + (w² − q²) sin² θ. The two positive factors S and C
stand for √(b² − q²) and √(w² − b²). -/
theorem kernel (b w S C v : ℝ) (hw : 0 < w) (hs : 0 < S) (hc : 0 < C)
    (db : b*v=S*C) :
    2*b/(w*C) * (v/S) = 2/w := by
  field_simp
  nlinarith only [db]

variable {ι : Type*} [Fintype ι]

/-- Positive integrand implies a quantitative tail constraint.
Use the normalized radial cell averages for the difference U−U₀.
The tail is represented by any nonnegative lower weights h. -/
theorem tail (a h D x : ι → ℝ) (M δ : ℝ)
    (ha : ∀ i, 0 ≤ a i)
    (diff : ∀ i, M*h i ≤ D i / x i)
    (survey : (∑ i, a i * (D i / x i)) ≤ δ) :
    M * (∑ i, a i * h i) ≤ δ := by
  rw [Finset.mul_sum]
  refine le_trans (Finset.sum_le_sum ?_) survey
  intro i _
  linarith only [mul_le_mul_of_nonneg_left (diff i) (ha i)]

/-- The angular survey excess bounds the proper length excess. -/
theorem length (a D x : ι → ℝ) (δ : ℝ)
    (ha : ∀ i, 0 ≤ a i) (hx : ∀ i, 0 < x i) (cap : ∀ i, x i ≤ 2)
    (pos : ∀ i, 0 ≤ D i)
    (survey : (∑ i, a i * (D i / x i)) ≤ δ) :
    (∑ i, a i * D i) ≤ 2 * δ := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left survey (by norm_num : (0:ℝ) ≤ 2))
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have h : D i ≤ (D i / x i) * 2 := by
    have e := mul_le_mul_of_nonneg_left (cap i) (div_nonneg (pos i) (hx i).le)
    rwa [div_mul_cancel₀ _ (hx i).ne'] at e
  linarith only [mul_le_mul_of_nonneg_left h (ha i)]

/-- For an exterior launch, the square of the critical sine is
27 v² (1−2v), where v=GM/r_launch. -/
theorem high (v : ℝ) (lo : 339264/2100000 ≤ v) (hi : v ≤ 1/3) :
    (68/100:ℝ)^2 < 27*v^2*(1-2*v) := by
  let a : ℝ := 339264/2100000
  have ha : 0 < a := by norm_num [a]
  have e : a ≤ v := lo
  have pos : 0 ≤ (v+a) - 2*(v^2+v*a+a^2) := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr hi) (ha.trans_le e).le,
      mul_nonneg (sub_nonneg.mpr hi) ha.le, mul_nonneg (sub_nonneg.mpr e) ha.le, e]
  have base : (68/100:ℝ)^2 < 27*a^2*(1-2*a) := by norm_num [a]
  refine lt_of_lt_of_le base (sub_nonneg.mp ?_)
  rw [show 27*v^2*(1-2*v) - 27*a^2*(1-2*a) =
    27*(v-a)*(v+a-2*(v^2+v*a+a^2)) by ring]
  exact mul_nonneg (mul_nonneg (by norm_num) (sub_nonneg.mpr e)) pos

/-- In the weak case q² ≤ (1−2μ/a)/(a²(1−2μ)),
where a≥1.9 is the outer radius in flat radius units. -/
theorem low (μ a : ℝ) (h : μ ≤ 133/1000) (start : 19/10 ≤ a) :
    (1-2*μ/a)/(a^2*(1-2*μ)) < (58/100:ℝ)^2 := by
  have ha : 0 < a := by linarith
  have hp : 0 < 1 - 2*μ := by linarith
  have e : (1-2*μ/a)/(1-2*μ) ≤ (1-2*(133/1000)/a)/(1-2*(133/1000)) := by
    rw [div_le_div_iff₀ hp (by norm_num)]
    field_simp
    linarith only [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ a-1 by linarith)]
  have b : (1-2*(133/1000)/a)/(1-2*(133/1000)) < (58/100:ℝ)^2*a^2 := by
    field_simp
    nlinarith only [start, mul_nonneg (sub_nonneg.mpr start) ha.le,
      mul_nonneg (sub_nonneg.mpr start) (sq_nonneg a)]
  rw [mul_comm (a^2), ← div_div, div_lt_iff₀ (pow_pos ha 2)]
  exact lt_of_le_of_lt e b

assert_no_sorry kernel
assert_no_sorry tail
assert_no_sorry length
assert_no_sorry high
assert_no_sorry low

end ReciprocalSeam.TurningLight
