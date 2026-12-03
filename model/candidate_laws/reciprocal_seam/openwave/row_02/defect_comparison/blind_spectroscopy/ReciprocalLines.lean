import Mathlib.Tactic

namespace ReciprocalSeam.ReciprocalLines

/-- A is the photon absorbed by a lower object initially at rest, D the
photon emitted by the upper object initially at rest on a separate replica.
The two-body shell equations follow by squaring total four-momentum. -/
theorem two_rest_energies (A D L U : ℝ) (hA : D < A) (hD : 0 < D)
    (hL : 0 < L)
    (absorption : U^2 - L^2 = 2*L*A)
    (emission : U^2 - L^2 = 2*U*D) :
    L = 2*A*D^2/(A^2-D^2) ∧ U = 2*A^2*D/(A^2-D^2) := by
  have ratio : U*D = L*A := by linarith
  have product : (U*D)^2 = (L*A)^2 := congrArg (fun z : ℝ => z^2) ratio
  have result : L*(L*(A^2-D^2)-2*A*D^2) = 0 := by
    linear_combination -product + D^2*absorption
  have eqL := (mul_eq_zero.mp result).resolve_left (ne_of_gt hL)
  have denom : A^2-D^2 ≠ 0 := by
    rw [sq_sub_sq]
    exact mul_ne_zero (by linarith) (by linarith)
  constructor
  · exact (eq_div_iff denom).mpr (sub_eq_zero.mp eqL)
  · apply (eq_div_iff denom).mpr
    apply (mul_right_cancel₀ (ne_of_gt hD))
    linear_combination (A^2-D^2)*ratio + A*eqL

end ReciprocalSeam.ReciprocalLines
