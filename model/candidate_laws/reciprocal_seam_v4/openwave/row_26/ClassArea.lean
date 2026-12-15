import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The finite ceiling here uses the unresolved colour multiplicities d.
It has no proper area or volume argument. The last two theorems concern
an independently surveyed area on an admitted fixed-volume tangent. -/

namespace ReciprocalSeam.ClassArea

open Real Finset
open scoped Topology

variable {ι : Type*} [Fintype ι]

noncomputable def logical (p : ι → ℝ) : ℝ := -∑ i, p i * log (p i)
noncomputable def unresolved (d p : ι → ℝ) : ℝ := ∑ i, p i * log (d i)

/-- The reference probability for each resolved logical eigenvalue is dᵢ/27.
Zero bins are allowed away from the reference. -/
theorem ceiling {d p : ι → ℝ} (hd : ∀ i, 0 < d i) (total : ∑ i, d i = 27)
    (hp : ∀ i, 0 ≤ p i) (norm : ∑ i, p i = 1) :
    logical p + unresolved d p ≤ log 27 := by
  have h : ∀ i, p i * (log (d i) - log 27 - log (p i)) ≤ d i / 27 - p i := by
    intro i
    have hz : (0 : ℝ) < 27 := by norm_num
    have hq := div_pos (hd i) hz
    rcases (hp i).eq_or_lt with e | e
    · rw [← e, zero_mul, sub_zero]
      exact hq.le
    have step := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hq e)) e.le
    rw [log_div hq.ne' e.ne', log_div (hd i).ne' hz.ne', mul_sub (p i) _ 1,
        mul_div_cancel₀ _ e.ne', mul_one] at step
    exact step
  have hs := sum_le_sum (s := univ) fun i _ => h i
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, div_eq_mul_inv, norm, total] at hs
  unfold logical unresolved
  linarith only [hs]

theorem saturated {d p : ι → ℝ} (hd : ∀ i, 0 < d i) (norm : ∑ i, p i = 1)
    (ref : ∀ i, p i = d i / 27) :
    logical p + unresolved d p = log 27 := by
  have h : ∀ i, log (p i) = log (d i) - log 27 := by
    intro i
    rw [ref i, log_div (hd i).ne' (by norm_num)]
  simp only [logical, unresolved, h, mul_sub, sum_sub_distrib, ← sum_mul, norm]
  ring

/-- Only the finite class ceiling is used at this step. -/
theorem entropy_slope {d : ι → ℝ} {p : ℝ → ι → ℝ} {ds k dw : ℝ}
    (hd : ∀ i, 0 < d i) (total : ∑ i, d i = 27)
    (law : ∀ᶠ t in 𝓝 (0 : ℝ), (∀ i, 0 ≤ p t i) ∧ (∑ i, p t i) = 1)
    (ref : ∀ i, p 0 i = d i / 27)
    (hs : HasDerivAt (fun t => logical (p t)) ds 0)
    (hz : HasDerivAt (fun t => unresolved d (p t)) (k * dw) 0) :
    ds = -k * dw := by
  have hm : IsLocalMax (fun t => logical (p t) + unresolved d (p t)) 0 :=
    law.mono fun _ ht =>
      (ceiling hd total ht.1 ht.2).trans_eq (saturated hd law.self_of_nhds.2 ref).symm
  linarith only [hm.hasDerivAt_eq_zero (hs.add hz)]

/-- A mismatch slope dp and a signed tagged response dR give the same
fixed-volume test. No physical stationarity is assumed in the equivalence. -/
theorem boundary_iff {dp dR dw J k ds η da : ℝ}
    (mismatch : dp = -dw / 4) (response : dR = J * dw) (gain : J ≠ 0)
    (entropy : ds = -k * dw) :
    (η * da + ds = 0 ↔ η * da = -4 * k * dp) ∧
    (η * da + ds = 0 ↔ η * da = k * dR / J) := by
  have eq : k * dR / J = k * dw := (div_eq_iff gain).mpr (by rw [response]; ring)
  rw [eq, mismatch, entropy]
  constructor <;> constructor <;> intro h <;> linarith only [h]

theorem opposite_sign {dp k η da : ℝ} (hk : 0 < k) (hη : 0 < η)
    (readout : η * da = -4 * k * dp) : 0 < da ↔ dp < 0 := by
  rw [← mul_pos_iff_of_pos_left hη, readout]
  have h : -4 * k < 0 := mul_neg_of_neg_of_pos (by norm_num) hk
  simp only [mul_pos_iff, h, not_lt.mpr h.le, false_and, true_and, false_or]

assert_no_sorry ceiling
assert_no_sorry saturated
assert_no_sorry entropy_slope
assert_no_sorry boundary_iff
assert_no_sorry opposite_sign

end ReciprocalSeam.ClassArea
