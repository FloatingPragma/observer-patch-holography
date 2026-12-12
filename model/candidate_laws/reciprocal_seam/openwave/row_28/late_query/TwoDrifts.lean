import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A scalar test for two independently calibrated drift readings.
The dust and vacuum relation between a reading and h times the function
below is an input. No fit of the nonnegative dust ratio M is required. -/

namespace ReciprocalSeam.TwoDrifts

noncomputable section

/-- x is one plus the measured redshift. M is the squared dust rate
divided by the squared positive vacuum rate. -/
def drift (x M : ℝ) : ℝ :=
  Real.sqrt (1 + M) - Real.sqrt (1 / x^2 + x*M)

private theorem radicand {x M : ℝ} (hx : 1 < x) (hM : 0 ≤ M) :
    0 ≤ 1 / x^2 + x*M := by
  have h : 0 < x := by linarith
  exact add_nonneg (div_nonneg zero_le_one (sq_nonneg x)) (mul_nonneg h.le hM)

private theorem weighted_root {x M : ℝ} (hx : 1 < x) (hM : 0 ≤ M) :
    Real.sqrt (1 / x^2 + x*M) < x * Real.sqrt (1 + M) := by
  have h : 0 < x := by linarith
  have hsq : x < x^2 := by nlinarith
  have hsmall : 1 / x^2 < 1 := by
    apply (div_lt_iff₀ (sq_pos_of_pos h)).2
    linarith
  apply (Real.sqrt_lt (radicand hx hM) (mul_nonneg h.le (Real.sqrt_nonneg _))).2
  rw [mul_pow, Real.sq_sqrt (by linarith : 0 ≤ 1 + M)]
  linarith [mul_le_mul_of_nonneg_right hsq.le hM]

/-- Compare the two increments by multiplying by the sum of the
corresponding roots. This also covers a vanishing first dust ratio. -/
theorem drift_strictAntiOn {x : ℝ} (hx : 1 < x) :
    StrictAntiOn (drift x) (Set.Ici 0) := by
  intro a ha b hb hab
  change 0 ≤ a at ha
  change 0 ≤ b at hb
  let A (m : ℝ) := Real.sqrt (1 + m)
  let B (m : ℝ) := Real.sqrt (1 / x^2 + x*m)
  have rise : 0 < A b - A a :=
    sub_pos.mpr (Real.sqrt_lt_sqrt (by linarith) (by linarith))
  have bound : B b + B a < x * A b + x * A a :=
    add_lt_add (weighted_root hx hb) (weighted_root hx ha)
  have aa : (A a)^2 = 1 + a := Real.sq_sqrt (by linarith)
  have ab : (A b)^2 = 1 + b := Real.sq_sqrt (by linarith)
  have ba : (B a)^2 = 1 / x^2 + x*a := Real.sq_sqrt (radicand hx ha)
  have bb : (B b)^2 = 1 / x^2 + x*b := Real.sq_sqrt (radicand hx hb)
  have cmp : (A b - A a) * (B b + B a) < (B b - B a) * (B b + B a) := by
    calc
      _ < (A b - A a) * (x * A b + x * A a) := mul_lt_mul_of_pos_left bound rise
      _ = x * ((A b)^2 - (A a)^2) := by ring
      _ = (B b)^2 - (B a)^2 := by rw [aa, ab, ba, bb]; ring
      _ = _ := by ring
  have inc := lt_of_mul_lt_mul_right cmp
    (add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))
  change A b - B b < A a - B a
  linarith only [inc]

/-- The unique change of sign on the physical half-line. -/
theorem drift_zero {x : ℝ} (hx : 1 < x) :
    drift x ((x + 1) / x^2) = 0 := by
  have h : x ≠ 0 := by linarith
  have eq : 1 + (x + 1) / x^2 = 1 / x^2 + x * ((x + 1) / x^2) := by
    field_simp
    ring
  unfold drift
  rw [eq, sub_self]

/-- Use the negative of the second drift when the calibrated sign is negative. -/
theorem neg_drift_strictMonoOn {x : ℝ} (hx : 1 < x) :
    StrictMonoOn (fun m => -(drift x m)) (Set.Ici 0) := by
  intro a ha b hb hab
  exact neg_lt_neg (drift_strictAntiOn hx ha hb hab)

variable {P Q : ℝ → ℝ} {M c h h₀ : ℝ}

/-- If both readings beat the reference at c, so does the vacuum rate. -/
theorem lower (p : AntitoneOn P (Set.Ici 0)) (q : MonotoneOn Q (Set.Ici 0))
    (hM : 0 ≤ M) (hc : 0 ≤ c) (hh : 0 ≤ h) (pc : 0 ≤ P c) (qc : 0 ≤ Q c)
    (first : h₀ * P c < h * P M) (second : h₀ * Q c < h * Q M) :
    h₀ < h := by
  rcases le_total M c with left | right
  · exact lt_of_mul_lt_mul_right
      (second.trans_le (mul_le_mul_of_nonneg_left (q hM hc left) hh)) qc
  · exact lt_of_mul_lt_mul_right
      (first.trans_le (mul_le_mul_of_nonneg_left (p hc hM right) hh)) pc

/-- If both readings fall below the reference at c, so does the vacuum rate. -/
theorem upper (p : AntitoneOn P (Set.Ici 0)) (q : MonotoneOn Q (Set.Ici 0))
    (hM : 0 ≤ M) (hc : 0 ≤ c) (hh : 0 ≤ h) (pc : 0 ≤ P c) (qc : 0 ≤ Q c)
    (first : h * P M < h₀ * P c) (second : h * Q M < h₀ * Q c) :
    h < h₀ := by
  rcases le_total M c with left | right
  · exact lt_of_mul_lt_mul_right
      ((mul_le_mul_of_nonneg_left (p hM hc left) hh).trans_lt first) pc
  · exact lt_of_mul_lt_mul_right
      ((mul_le_mul_of_nonneg_left (q hc hM right) hh).trans_lt second) qc

end

end ReciprocalSeam.TwoDrifts
