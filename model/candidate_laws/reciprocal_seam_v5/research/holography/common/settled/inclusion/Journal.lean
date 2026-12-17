import Split

/-! First public disclosure on a finite list of cuts. The aperture is
    advanced by one repeated comparison. All cuts use the same polar draw. -/
namespace V5Common.Journal

noncomputable section

/-- t is the square root of C-pole survival, h is a clock ratio.
    Clip below zero when interpreting this threshold as a probability. -/
def threshold (t h : ℝ) := (1 + t^2 - 2*t*h) / (1 - t^2)

theorem crossing (u h : ℝ) {t : ℝ} (pos : 0 < t) (lt : t < 1) :
    h ≤ ((1-u) + (1+u)*t^2)/(2*t) ↔ u ≤ threshold t h := by
  have den : 0 < 1 - t^2 := by nlinarith
  unfold threshold
  rw [le_div_iff₀ (by positivity), le_div_iff₀ den]
  constructor <;> intro H <;> linarith

/-- Increasing attenuation only adds records, even for empirically
    calibrated probabilities, whenever the centre clock is fastest. -/
theorem ordered {a b h : ℝ} (ha : 0 < a) (hab : a ≤ b) (hb : b < 1)
    (hh : 1 ≤ h) : threshold b h ≤ threshold a h := by
  have d : 0 < 1-a^2 := by nlinarith
  have e : 0 < 1-b^2 := by nlinarith
  have u : 0 ≤ h*(1+a*b)-(a+b) := by
    have nonneg := mul_nonneg (sub_nonneg.mpr hh)
      (show 0 ≤ 1+a*b from by have : 0 < b := lt_of_lt_of_le ha hab; positivity)
    nlinarith [mul_nonneg (sub_nonneg.mpr (hab.trans hb.le)) (sub_nonneg.mpr hb.le)]
  unfold threshold
  apply (div_le_div_iff₀ e d).mpr
  linarith only [mul_nonneg (sub_nonneg.mpr hab) u]

variable {ι κ : Type} [Fintype ι] [Fintype κ]

/-- c is the fixed entropy of waiting versus first-disclosure slot.
    Within slot j, a j i is the conditional weight of preparation i. -/
def entropy (c : ℝ) (m : κ → ℝ) (a : κ → ι → ℝ) (x : ι → ℝ) :=
  c + ∑ j, m j * Split.entropy (∑ i, a j i * x i)

/-- The same marginal activation, now for the observer who also knows
    the first slot. There is no independent gate at each radius. -/
theorem prefix_rate (c : ℝ) (m : κ → ℝ) (a : κ → ι → ℝ) (w b : ι → ℝ)
    (mass : ∀ j, ∑ i, a j i = 1)
    (marginal : ∀ i, ∑ j, m j * a j i = w i * b i)
    {p : ι → ℝ → ℝ} {v : ι → ℝ} (ref : ∀ i, p i 0 = 1/2)
    (dp : ∀ i, HasDerivAt (p i) (v i) 0) :
    HasDerivAt (fun t => entropy c m a (fun i => p i t))
      (Real.log 2 * ∑ i, w i * (b i*v i)) 0 := by
  have slot (j : κ) : HasDerivAt
      (fun t => Split.entropy (∑ i, a j i * p i t))
      (Real.log 2 * ∑ i, a j i * v i) 0 := by
    apply Split.entropy_rate
    · exact HasDerivAt.fun_sum fun i _ => (dp i).const_mul _
    · simp only [ref, ← Finset.sum_mul, mass, one_mul]
  have law : HasDerivAt
      (fun t => ∑ j, m j * Split.entropy (∑ i, a j i*p i t))
      (∑ j, m j * (Real.log 2 * ∑ i, a j i * v i)) 0 :=
    HasDerivAt.fun_sum fun j _ => (slot j).const_mul _
  have eq (j : κ) : m j * (Real.log 2 * ∑ i, a j i * v i) =
      Real.log 2 * ∑ i, m j * a j i * v i := by
    rw [mul_left_comm]
    simp [Finset.mul_sum, mul_assoc]
  simp_rw [eq] at law
  rw [← Finset.mul_sum, Finset.sum_comm] at law
  simp only [← Finset.sum_mul, marginal] at law
  simp only [mul_assoc] at law
  exact law.const_add _

/-- A marginal D/B/blank reader has only two effective conditional
    probabilities for the event "occupied" after any random decoder. -/
theorem no_decoder {x y p q P Q : ℝ} (x1 : x ≤ 1) (y0 : 0 ≤ y)
    (orderedInput : q ≤ p) (gain : p-q < P-Q)
    (hi : P = p*x+(1-p)*y) (lo : Q = q*x+(1-q)*y) : False := by
  rw [hi, lo] at gain
  nlinarith [mul_nonneg (sub_nonneg.mpr orderedInput)
    (show 0 ≤ 1-x+y by linarith)]

assert_no_sorry crossing
assert_no_sorry ordered
assert_no_sorry prefix_rate
assert_no_sorry no_decoder
#print axioms prefix_rate
#print axioms no_decoder

end
end V5Common.Journal
