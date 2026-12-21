import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Reversing the phase and exchanging the boundary ports

The two experiments must have the same boundary block D. The adjoint
relations and commutation below are hypotheses on the actual matrices.
At real probability entries the adjoint simply exchanges the indices.
-/

namespace OPH.Duet.Reversal

open Matrix

variable {n p : Type*} [Fintype n] [DecidableEq n]
variable {Bp Bm Ap Am Rp Rm T : Matrix n n ℂ} {D Xp Xm : Matrix n p ℂ}

/-- This algebraic identity uses the total matrix inverse. To interpret
it as the response of a linear system one needs actual solutions. -/
theorem inverse_response (adj : Bm = Bpᴴ) (D : Matrix n p ℂ) :
    Dᴴ * Bm⁻¹ * D = (Dᴴ * Bp⁻¹ * D)ᴴ := by
  simp only [adj, conjTranspose_mul, conjTranspose_conjTranspose,
    conjTranspose_nonsing_inv, Matrix.mul_assoc]

omit [DecidableEq n] in
/-- For actual solutions, invertibility of the interior B is unnecessary. -/
theorem solutions (adj : Bm = Bpᴴ) (plus : Bp * Xp = D) (minus : Bm * Xm = D) :
    Dᴴ * Xm = (Dᴴ * Xp)ᴴ := by
  calc
    Dᴴ * Xm = (Bp * Xp)ᴴ * Xm := by rw [plus]
    _ = Xpᴴ * (Bm * Xm) := by rw [conjTranspose_mul, Matrix.mul_assoc, adj]
    _ = (Dᴴ * Xp)ᴴ := by rw [minus, conjTranspose_mul, conjTranspose_conjTranspose]

omit [DecidableEq n] in
/-- With real readings, exchanging the launch and return ports implements
the reversed response. -/
theorem port_reading (adj : Bm = Bpᴴ) (plus : Bp * Xp = D) (minus : Bm * Xm = D)
    (i j : p) : ((Dᴴ * Xm) i j).re = ((Dᴴ * Xp) j i).re := by
  rw [solutions adj plus minus]
  simp

noncomputable def B (A R T : Matrix n n ℂ) : Matrix n n ℂ := R⁻¹ * (A + R * T)

/-- The order of R and T is essential. No commutation with T is used. -/
theorem factored_adjoint (hr : Rm = Rpᴴ) (ha : Am = Apᴴ) (ht : T = Tᴴ)
    (comm : Ap * Rp = Rp * Ap) (unit : IsUnit Rp.det) :
    B Am Rm T = (B Ap Rp T)ᴴ := by
  have other : IsUnit Rm.det := by
    rw [hr, det_conjTranspose]
    exact unit.star
  have swap : Rp⁻¹ * Ap = Ap * Rp⁻¹ := calc
    _ = Rp⁻¹ * (Ap * Rp) * Rp⁻¹ := by
      rw [Matrix.mul_assoc Rp⁻¹, mul_nonsing_inv_cancel_right _ _ unit]
    _ = _ := by rw [comm, nonsing_inv_mul_cancel_left _ _ unit]
  unfold B
  rw [Matrix.mul_add, Matrix.mul_add, nonsing_inv_mul_cancel_left _ _ other,
    nonsing_inv_mul_cancel_left _ _ unit, swap, conjTranspose_add,
    conjTranspose_mul, conjTranspose_nonsing_inv, hr, ha, ← ht]

theorem reduce {A R : Matrix n n ℂ} {X : Matrix n p ℂ}
    (unit : IsUnit R.det) (solve : (A + R * T) * X = R * D) :
    B A R T * X = D := by
  rw [B, Matrix.mul_assoc, solve, nonsing_inv_mul_cancel_left _ _ unit]

/-- Both original systems, before left multiplication by R inverse. -/
theorem factored_solutions (hr : Rm = Rpᴴ) (ha : Am = Apᴴ) (ht : T = Tᴴ)
    (comm : Ap * Rp = Rp * Ap) (unit : IsUnit Rp.det)
    (plus : (Ap + Rp * T) * Xp = Rp * D) (minus : (Am + Rm * T) * Xm = Rm * D) :
    Dᴴ * Xm = (Dᴴ * Xp)ᴴ := by
  have other : IsUnit Rm.det := by
    rw [hr, det_conjTranspose]
    exact unit.star
  exact solutions (factored_adjoint hr ha ht comm unit)
    (reduce unit plus) (reduce other minus)

assert_no_sorry inverse_response
assert_no_sorry solutions
assert_no_sorry port_reading
assert_no_sorry factored_adjoint
assert_no_sorry reduce
assert_no_sorry factored_solutions

end OPH.Duet.Reversal
