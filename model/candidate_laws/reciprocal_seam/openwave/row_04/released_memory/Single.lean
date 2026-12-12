import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! One real contrast at one positive wait bounds all three aligned returns.
The release model gives the contrast law, the chart moments and their common
positive scale. The statistical lower limit on the contrast is an input. -/

namespace ReciprocalSeam.OW04.Single

/-- The attenuation alone puts the phase in the small-angle interval.
This excludes arbitrarily many turns even when only a cosine is read. -/
theorem small_angle {x l t θ : ℝ} (hx : 99/100 < x) (hl : 1/20 < l)
    (ht : l ≤ t) (hθ : 0 < θ)
    (reading : x ≤ Real.exp (-(t*θ)) * Real.cos θ) :
    θ < 1/2 ∧ x + x*l*θ ≤ Real.cos θ := by
  have xpos : 0 < x := by linarith
  have damp := mul_le_mul_of_nonneg_left reading (Real.exp_pos (t*θ)).le
  rw [← mul_assoc, Real.exp_neg, mul_inv_cancel₀ (Real.exp_pos (t*θ)).ne', one_mul] at damp
  have first := Real.add_one_le_exp (t*θ)
  have cmp : l*θ ≤ t*θ := mul_le_mul_of_nonneg_right ht hθ.le
  have bound : x + x*l*θ ≤ Real.cos θ := by
    linarith [mul_le_mul_of_nonneg_right (show l*θ + 1 ≤ Real.exp (t*θ) by linarith) xpos.le]
  refine ⟨?_, bound⟩
  have prod : (99/100 : ℝ)*(1/20) < x*l := by
    linarith [mul_pos (sub_pos.mpr hx) (sub_pos.mpr hl)]
  linarith [mul_lt_mul_of_pos_right prod hθ, Real.cos_le_one θ]

/-- On this interval the fourth-order remainder is smaller than θ²/24. -/
theorem cosine {θ : ℝ} (lo : 0 < θ) (hi : θ < 1/2) :
    Real.cos θ ≤ 1 - (11/24)*θ^2 := by
  have h := le_of_abs_le (Real.cos_bound (x := θ) (by rw [abs_of_pos lo]; linarith))
  rw [abs_of_pos lo] at h
  have sq : θ^2 ≤ 1/4 := by nlinarith
  have p := mul_le_mul_of_nonneg_right sq (sq_nonneg θ)
  linarith [sq_nonneg θ]

/-- The chart gives l = 7r/60 + m/20 as a lower bound for the first
loss per unit scale. Only the real part of the overlap is needed here. -/
theorem quadratic {x l t θ : ℝ} (hx : 99/100 < x) (hl : 1/20 < l)
    (ht : l ≤ t) (hθ : 0 < θ)
    (reading : x ≤ Real.exp (-(t*θ)) * Real.cos θ) :
    (11/24)*θ^2 + x*l*θ ≤ 1-x := by
  obtain ⟨hi, bound⟩ := small_angle hx hl ht hθ reading
  linarith [cosine hθ hi]

/-- A conservative contrast of 0.99142 and slope of 0.05468
force the shared scale below 0.09. -/
theorem scale {t θ : ℝ} (ht : 5468/100000 ≤ t) (hθ : 0 < θ)
    (reading : 99142/100000 ≤ Real.exp (-(t*θ)) * Real.cos θ) :
    θ < 9/100 := by
  have q := quadratic (by norm_num) (by norm_num) ht hθ reading
  by_contra! h
  nlinarith [sq_nonneg (θ - 9/100)]

/-- A contact's later optical loss is bounded by twice its total weight G.
The cap 0.614 applies to the weight per unit scale on any of the three. -/
theorem retention {t θ G loss : ℝ} (ht : 5468/100000 ≤ t) (hθ : 0 < θ)
    (reading : 99142/100000 ≤ Real.exp (-(t*θ)) * Real.cos θ)
    (weight : G ≤ θ*(614/1000)) (later : loss ≤ 2*G) :
    G < (9/100)*(614/1000) ∧ 94474/100000 < (1 + Real.exp (-loss))/2 := by
  have limit := scale ht hθ reading
  constructor
  · linarith
  · linarith [Real.add_one_le_exp (-loss)]

/-- The exact launch moments (r,m) from the three contacts in readings.json. -/
def chartPair (r m : ℝ) : Prop :=
  (r = 2278622588214607331/13746576182081212281 ∧ m = 41/58) ∨
  (r = 171216451621932464/654598865813391061 ∧ m = 35/29) ∨
  (r = 1267060040677942843/4582192060693737427 ∧ m = 29/20)

/-- Round the calibration slope down and the later weight up. -/
theorem chart_bounds {r m : ℝ} (pair : chartPair r m) :
    5468/100000 ≤ 7*r/60 + m/20 ∧ 7*r/2 - m/4 ≤ 614/1000 := by
  rcases pair with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> norm_num

/-- The initial contrast and slope refer to the calibration pair. The
weight and loss can refer to a different contact and any finite wait.
All three share the same positive θ under the optical construction. -/
theorem any_contact {r₀ m₀ r m t θ G loss : ℝ}
    (cal : chartPair r₀ m₀) (target : chartPair r m) (hθ : 0 < θ)
    (slope : 7*r₀/60 + m₀/20 ≤ t)
    (reading : 99142/100000 ≤ Real.exp (-(t*θ)) * Real.cos θ)
    (weight : G ≤ θ*(7*r/2 - m/4)) (later : loss ≤ 2*G) :
    θ < 9/100 ∧ G < (9/100)*(614/1000) ∧
      94474/100000 < (1 + Real.exp (-loss))/2 := by
  have ht := (chart_bounds cal).1.trans slope
  have cap := weight.trans (mul_le_mul_of_nonneg_left (chart_bounds target).2 hθ.le)
  exact ⟨scale ht hθ reading, retention ht hθ reading cap later⟩

/-- At wait one the ordinary 1–3 return gives 8,553,968,580 blanks in
2^33 trials across all spectator reports. Assume the signed contrast is
accurate to 0.0002. There is no quadrature or spectator conditioning here. -/
theorem ordinary {r m t θ G loss : ℝ} (target : chartPair r m) (hθ : 0 < θ)
    (slope : 7*(2278622588214607331/13746576182081212281)/60 + (41/58)/20 ≤ t)
    (error : |(2*8553968580 / 8589934592 - 1) -
      Real.exp (-(t*θ)) * Real.cos θ| ≤ 2/10000)
    (weight : G ≤ θ*(7*r/2 - m/4)) (later : loss ≤ 2*G) :
    θ < 9/100 ∧ G < (9/100)*(614/1000) ∧
      94474/100000 < (1 + Real.exp (-loss))/2 := by
  have reading : 99142/100000 ≤ Real.exp (-(t*θ)) * Real.cos θ := by
    linarith [le_of_abs_le error]
  exact any_contact (Or.inl ⟨rfl, rfl⟩) target hθ slope reading weight later

end ReciprocalSeam.OW04.Single
