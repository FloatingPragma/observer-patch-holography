import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite conditional focusing bound for apertures of arbitrary positive area.
Use the observer's signed contrast after cancelling fixed offsets in detector
units (Shuttle.Aperture.offset in ../rest/Aperture.lean). E and F are area
integrals of energy density and mean focusing over six null directions.
The flux calibration and the energy and optical inequalities are hypotheses.
The conclusion weights each integrated reading by its own aperture area. -/

namespace Shuttle.Focus

variable {ι : Type*} {s : Finset ι} {w f a E F : ι → ℝ} {κ L B : ℝ}

/-- First work in flux units. Multiplication by each positive area before
summing removes the need for a common upper bound on aperture sizes. -/
theorem physical (contrast : 0 < L) (size : 0 < B) (coupling : 0 < κ)
    (measured : L ≤ ∑ i ∈ s, w i * f i)
    (norm : ∑ i ∈ s, w i ^ 2 = B)
    (area : ∀ i ∈ s, 0 < a i)
    (electric : ∀ i ∈ s, f i ^ 2 / (2 * a i) ≤ E i)
    (optical : ∀ i ∈ s, (4 * κ / 3) * E i ≤ F i) :
    (2 * κ / 3) * L ^ 2 / B ≤ ∑ i ∈ s, a i * F i := by
  have cs := (pow_le_pow_left₀ contrast.le measured 2).trans
    (Finset.sum_mul_sq_le_sq_mul_sq s w f)
  rw [norm] at cs
  have hk : 0 ≤ 2 * κ / 3 := by positivity
  have point (i : ι) (hi : i ∈ s) : (2 * κ / 3) * f i ^ 2 ≤ a i * F i := by
    have ha := area i hi
    have bound := (div_le_iff₀' (mul_pos (by norm_num : (0 : ℝ) < 2) ha)).mp (electric i hi)
    calc
      _ ≤ (2 * κ / 3) * (2 * a i * E i) := mul_le_mul_of_nonneg_left bound hk
      _ = a i * ((4 * κ / 3) * E i) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (optical i hi) ha.le
  have total := Finset.sum_le_sum point
  rw [← Finset.mul_sum] at total
  apply (div_le_iff₀' size).mpr
  calc
    _ ≤ (2 * κ / 3) * (B * ∑ i ∈ s, f i ^ 2) := mul_le_mul_of_nonneg_left cs hk
    _ = B * ((2 * κ / 3) * ∑ i ∈ s, f i ^ 2) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left total size.le

/-- A common conversion e from detector readings to physical flux. -/
theorem fixed {e : ℝ} (contrast : 0 < L) (size : 0 < B)
    (coupling : 0 < κ) (unit : 0 < e)
    (measured : L ≤ ∑ i ∈ s, w i * f i)
    (norm : ∑ i ∈ s, w i ^ 2 = B)
    (area : ∀ i ∈ s, 0 < a i)
    (electric : ∀ i ∈ s, (e * f i) ^ 2 / (2 * a i) ≤ E i)
    (optical : ∀ i ∈ s, (4 * κ / 3) * E i ≤ F i) :
    (2 * κ * e ^ 2 / 3) * L ^ 2 / B ≤ ∑ i ∈ s, a i * F i := by
  have scaled : e * L ≤ ∑ i ∈ s, w i * (e * f i) := by
    apply (mul_le_mul_of_nonneg_left measured unit.le).trans_eq
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  apply le_trans _ (physical (f := fun i => e * f i) (mul_pos unit contrast)
    size coupling scaled norm area electric optical)
  exact le_of_eq (by ring)

/-- With a conversion that varies by aperture or cut, divide the weights
by the respective conversion factors only after removing detector offsets. -/
theorem varying {e : ι → ℝ} (contrast : 0 < L) (size : 0 < B)
    (coupling : 0 < κ) (units : ∀ i ∈ s, 0 < e i)
    (measured : L ≤ ∑ i ∈ s, w i * f i)
    (norm : ∑ i ∈ s, (w i / e i) ^ 2 = B)
    (area : ∀ i ∈ s, 0 < a i)
    (electric : ∀ i ∈ s, (e i * f i) ^ 2 / (2 * a i) ≤ E i)
    (optical : ∀ i ∈ s, (4 * κ / 3) * E i ≤ F i) :
    (2 * κ / 3) * L ^ 2 / B ≤ ∑ i ∈ s, a i * F i := by
  apply physical (w := fun i => w i / e i) (f := fun i => e i * f i)
    contrast size coupling _ norm area electric optical
  apply measured.trans_eq
  refine Finset.sum_congr rfl fun i hi => ?_
  have he := (units i hi).ne'
  field_simp

assert_no_sorry physical
assert_no_sorry fixed
assert_no_sorry varying
#print axioms physical
#print axioms fixed
#print axioms varying

end Shuttle.Focus
