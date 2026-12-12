import ObserverPatchHolography.EinsteinBranch.SharedRecordGravity
import Mathlib.Util.AssertNoSorry

/-!
Readouts of the joined guard detector. The measured ordinary prices, the
comparability of electric preparations and the cold proper-ball transfer enter
as explicit hypotheses. No charge in these lemmas is inferred from a galaxy.
-/

set_option autoImplicit false

namespace ActiveProfile

open Finset

variable {I : Type*} [Fintype I]

/-- A product of individual stock tilts and a price for the complete
electric class has log ratio in the ordinary span. Matching that span
exactly forces equality, even at finite exposure. -/
theorem independent_tilt (p q : I → ℝ) (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)
    (matched : ∑ i, (p i - q i) * (Real.log (p i) - Real.log (q i)) = 0) :
    p = q := by
  have nonneg (i : I) : 0 ≤ (p i - q i) * (Real.log (p i) - Real.log (q i)) := by
    rcases le_total (q i) (p i) with h | h
    · exact mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr (Real.log_le_log (hq i) h))
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h)
        (sub_nonpos.mpr (Real.log_le_log (hp i) h))
  funext i
  have h := (sum_eq_zero_iff_of_nonneg (fun k _ => nonneg k)).mp matched i (mem_univ i)
  rcases mul_eq_zero.mp h with h | h
  · exact sub_eq_zero.mp h
  · exact (Real.log_injOn_pos (hp i) (hq i) (sub_eq_zero.mp h))

/-- The independent contact price determines the first variation on every
direction with fixed one-owner prices. D is the ordinary information in bits
relative to the most probable bin. L is the measured squared load contrast. -/
theorem joined_reading (D L A B d : I → ℝ) (k : ℝ)
    (price : ∀ i, 2 * D i = L i + k * A i + B i)
    (ha : ∑ i, d i * A i = 0) (hb : ∑ i, d i * B i = 0) :
    ∑ i, d i * D i = (∑ i, d i * L i) / 2 := by
  have eq (i : I) : 2 * (d i * D i) =
      d i * L i + k * (d i * A i) + d i * B i := by
    linear_combination d i * price i
  have h := congrArg (fun f : I → ℝ => ∑ i, f i) (funext eq)
  simp only [sum_add_distrib, ← mul_sum, ha, hb] at h
  linarith

/-- The perpendicular correction is the unique closest balanced contrast.
Here u is the empirical opening change, d the chosen direction and e any
other admissible direction. The control prices annihilate e-d. -/
theorem closest_contrast (u d e : I → ℝ)
    (orth : ∑ i, (u i - d i) * (e i - d i) = 0) :
    (∑ i, (u i - e i)^2) = (∑ i, (u i - d i)^2) +
      ∑ i, (e i - d i)^2 := by
  have eq (i : I) : (u i - e i)^2 =
      (u i - d i)^2 + (e i - d i)^2 - 2 * ((u i - d i) * (e i - d i)) := by ring
  simp_rw [eq, sum_sub_distrib, sum_add_distrib, ← mul_sum, orth, mul_zero, sub_zero]

/-- D and S are the raw and residual prices. Controls annihilate their
difference. On a uniform sharp reference, fixing the mean squared score u
bounds the squared entropy slope by its product with the residual variance. -/
theorem rms_bound (D S u : I → ℝ) (v : ℝ)
    (matched : (∑ i, u i * (D i - S i)) = 0)
    (variance : (∑ i, (S i)^2) = Fintype.card I * v) :
    (∑ i, u i * D i)^2 ≤ (∑ i, (u i)^2) * (Fintype.card I * v) := by
  simp only [mul_sub, sum_sub_distrib] at matched
  rw [sub_eq_zero.mp matched, ← variance]
  exact sum_mul_sq_le_sq_mul_sq univ u S

/-- An arbitrary balanced binary verdict cannot gain more than the sign
of the sum of residual prices. A tie has zero price. -/
theorem bit_bound (D S u : I → ℝ)
    (matched : (∑ i, u i * (D i - S i)) = 0)
    (bounded : ∀ i, |u i| ≤ 1) :
    (∑ i, u i * D i) ≤ ∑ i, |S i| := by
  simp only [mul_sub, sum_sub_distrib] at matched
  rw [sub_eq_zero.mp matched]
  apply sum_le_sum
  intro i _
  calc
    u i * S i ≤ |u i * S i| := le_abs_self _
    _ = |u i| * |S i| := abs_mul _ _
    _ ≤ 1 * |S i| := mul_le_mul_of_nonneg_right (bounded i) (abs_nonneg _)
    _ = |S i| := one_mul _

/-- The three complete Gauss preparations supply the triples below,
identified by exact linear response on all 88 balanced directions. If each
translated reading is independent of the preparation, every response type
except 7 vanishes. Withholding the field is unnecessary for the result. -/
theorem field_independent (q : Fin 15 → ℝ)
    (blank : q 0 = 0)
    (t1 : q 1 = q 2 ∧ q 2 = q 0)
    (t2 : q 1 = q 2 ∧ q 2 = q 9)
    (t3 : q 3 = q 4 ∧ q 4 = q 0)
    (t4 : q 3 = q 4 ∧ q 4 = q 8)
    (t5 : q 3 = q 10 ∧ q 10 = q 11)
    (t6 : q 5 = q 4 ∧ q 4 = q 6)
    (t7 : q 5 = q 4 ∧ q 4 = q 14)
    (t8 : q 12 = q 2 ∧ q 2 = q 0)
    (t9 : q 13 = q 4 ∧ q 4 = q 6) :
    ∀ i, i ≠ 7 → q i = 0 := by
  intro i hi
  fin_cases i <;> simp at hi ⊢ <;> grind

end ActiveProfile

namespace OPH.EinsteinBranch.SharedRecord

/-- The registered change has bounded symmetric exposure 1/16 and the
contact slope is 1/11 per exposure. On a cold proper ball satisfying the
matching, area and stationarity tests, the indicated error budget suffices
for positive static source. These physical hypotheses are explicit. -/
theorem contact_positive (G T : Mat 3) (s sLum a : Fin 5 → ℝ)
    (Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ r, |sLum r - 2 * Real.pi * Quantitative.coefficient ℓ *
      quadOf T (StaticScalar.probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ *
      (quadOf G (StaticScalar.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es)
    (hcold : ∀ r, s r - sLum r =
      ((1 / 16) * (1 / 11) * Real.log 2 / 2) * (StaticScalar.probes r 0)^2)
    (budget : eb + η * ea + es < Real.log 2 / 1408) :
    0 < StaticScalar.staticScalar (Quantitative.residual G T Λ η) := by
  exact shared_record_cold_pos G T s sLum a _ Λ η ℓ eb ea es hη hℓ hb ha hs hcold
    (by linarith)

end OPH.EinsteinBranch.SharedRecord

assert_no_sorry ActiveProfile.independent_tilt
assert_no_sorry ActiveProfile.joined_reading
assert_no_sorry ActiveProfile.closest_contrast
assert_no_sorry ActiveProfile.rms_bound
assert_no_sorry ActiveProfile.bit_bound
assert_no_sorry ActiveProfile.field_independent
assert_no_sorry OPH.EinsteinBranch.SharedRecord.contact_positive
#print axioms ActiveProfile.independent_tilt
#print axioms ActiveProfile.joined_reading
#print axioms ActiveProfile.closest_contrast
#print axioms ActiveProfile.rms_bound
#print axioms ActiveProfile.bit_bound
#print axioms ActiveProfile.field_independent
#print axioms OPH.EinsteinBranch.SharedRecord.contact_positive
