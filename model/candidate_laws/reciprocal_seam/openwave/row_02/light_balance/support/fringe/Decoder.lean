import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite inversion of three logarithmic visibility losses and two unwrapped
phases. The response equations, a resolved first loss and a calibrated step
are hypotheses. The result leaves directions of zero weight unconstrained. -/

namespace ReciprocalSeam.Row02.LightBalance.Fringe
set_option autoImplicit false

variable {J : Type*} [Fintype J] (w r : J → ℝ) {D1 D2 D3 : ℝ}

/-- The residual equals the first loss times the weighted squared deviations. -/
theorem variance_identity
    (d1 : D1 = ∑ j, w j) (d2 : D2 = ∑ j, w j * (2 + r j))
    (d3 : D3 = ∑ j, w j * (1 + r j)^2) (pos : 0 < D1) :
    D3 * D1 - (D2 - D1)^2 =
      D1 * ∑ j, w j * (r j - (D2 / D1 - 2))^2 := by
  let b := D2 / D1
  have hb : b * D1 = D2 := div_mul_cancel₀ _ pos.ne'
  have expand : (∑ j, w j * (r j - (b - 2))^2) =
      D3 - 2 * (b - 1) * D2 + (b^2 - 1) * D1 := by
    rw [d3, d2, d1, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib,
      ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j _
    ring
  rw [expand, ← hb]
  ring

/-- Exact equality selects one recurrence coefficient on the visible support.
Several directions may have that same coefficient. -/
theorem single_frequency_iff (hw : ∀ j, 0 ≤ w j)
    (d1 : D1 = ∑ j, w j) (d2 : D2 = ∑ j, w j * (2 + r j))
    (d3 : D3 = ∑ j, w j * (1 + r j)^2) (pos : 0 < D1) :
    D3 * D1 = (D2 - D1)^2 ↔ ∀ j, 0 < w j → r j = D2 / D1 - 2 := by
  rw [← sub_eq_zero, variance_identity w r d1 d2 d3 pos, mul_eq_zero,
    or_iff_right pos.ne', Finset.sum_eq_zero_iff_of_nonneg
      (fun j _ => mul_nonneg (hw j) (sq_nonneg _))]
  constructor
  · intro hz j hj
    have hs := (mul_eq_zero.mp (hz j (Finset.mem_univ _))).resolve_left hj.ne'
    exact sub_eq_zero.mp (sq_eq_zero_iff.mp hs)
  · intro he j _
    rcases (hw j).eq_or_lt with hj | hj
    · rw [← hj, zero_mul]
    · rw [he j hj, sub_self, zero_pow (by decide : 2 ≠ 0), mul_zero]

/-- The unknown oscillating contribution cancels in this two-phase comparison. -/
theorem slope {h Δ r s φ1 φ2 : ℝ} (hh : h ≠ 0) (hr : r ≠ 2)
    (p1 : φ1 = -h * Δ - s) (p2 : φ2 = -2 * h * Δ - r * s) :
    Δ = (r * φ1 - φ2) / (h * (2 - r)) := by
  apply (eq_div_iff (mul_ne_zero hh (sub_ne_zero.mpr hr.symm))).mpr
  rw [p1, p2]
  ring

assert_no_sorry variance_identity
assert_no_sorry single_frequency_iff
assert_no_sorry slope

end ReciprocalSeam.Row02.LightBalance.Fringe
