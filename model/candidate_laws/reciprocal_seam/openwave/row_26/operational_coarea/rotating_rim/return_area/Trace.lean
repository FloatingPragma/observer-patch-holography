import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One constraint on a finite resolvent. All vectors use the original orthonormal
coordinates. The closed solution is embedded in the open space with zero
response in the removed direction. The scalar g must be nonzero when using
the inverse properties. The trace calculation works without symmetry.
-/

namespace ReciprocalSeam.ReturnArea
open Matrix
open scoped Matrix
set_option autoImplicit false

variable {ι K : Type*} [Fintype ι] [Field K]
variable (R : Matrix ι ι K) (d : ι → K)

/-- The seam constraint is dᵀx = 0. -/
def closed : Matrix ι ι K :=
  R - (d ⬝ᵥ (R *ᵥ d))⁻¹ • (R * vecMulVec d d * R)

theorem closed_apply (b : ι → K) :
    closed R d *ᵥ b = R *ᵥ b - ((d ⬝ᵥ (R *ᵥ b)) / (d ⬝ᵥ (R *ᵥ d))) • (R *ᵥ d) := by
  rw [closed, mul_vecMulVec, vecMulVec_mul, sub_mulVec, smul_mulVec,
      vecMulVec_mulVec, ← dotProduct_mulVec]
  ext i
  simp [div_eq_mul_inv]
  ring

theorem kills (hg : d ⬝ᵥ (R *ᵥ d) ≠ 0) : closed R d *ᵥ d = 0 := by
  rw [closed_apply, div_self hg, one_smul, sub_self]

theorem constrained (hg : d ⬝ᵥ (R *ᵥ d) ≠ 0) (b : ι → K) :
    d ⬝ᵥ (closed R d *ᵥ b) = 0 := by
  rw [closed_apply, dotProduct_sub, dotProduct_smul, smul_eq_mul, div_mul_cancel₀ _ hg, sub_self]

variable [DecidableEq ι]

/-- AR = I implies that the residual of the closed solve is parallel to d. -/
theorem residual (A : Matrix ι ι K) (h : A * R = 1) (b : ι → K) :
    A *ᵥ (closed R d *ᵥ b) =
      b - ((d ⬝ᵥ (R *ᵥ b)) / (d ⬝ᵥ (R *ᵥ d))) • d := by
  rw [closed_apply, mulVec_sub, mulVec_smul, mulVec_mulVec, mulVec_mulVec, h,
      one_mulVec, one_mulVec]

/-- RA = I implies an exact inverse on the constrained subspace. -/
theorem inverse_on (A : Matrix ι ι K) (h : R * A = 1)
    (x : ι → K) (hx : d ⬝ᵥ x = 0) :
    closed R d *ᵥ (A *ᵥ x) = x := by
  rw [closed_apply, mulVec_mulVec, h, one_mulVec, hx, zero_div, zero_smul, sub_zero]

/-- If the columns of J span the surviving space isometrically, its
compressed inverse equals the rank-one correction on the open space.
The coverage assumption is needed only for vectors orthogonal to d. -/
theorem lift_inverse {κ : Type*} [Fintype κ] [DecidableEq κ]
    (J : Matrix ι κ K) (S : Matrix κ κ K) (A : Matrix ι ι K)
    (hg : d ⬝ᵥ (R *ᵥ d) ≠ 0) (h : A * R = 1)
    (hJ : Jᵀ *ᵥ d = 0)
    (cover : ∀ x, d ⬝ᵥ x = 0 → J *ᵥ (Jᵀ *ᵥ x) = x)
    (hinv : S * (Jᵀ * A * J) = 1) :
    J * S * Jᵀ = closed R d := by
  have action (b : ι → K) : (J * S * Jᵀ) *ᵥ b = closed R d *ᵥ b := by
    have hx := cover _ (constrained R d hg b)
    have projected : (Jᵀ * A * J) *ᵥ (Jᵀ *ᵥ (closed R d *ᵥ b)) = Jᵀ *ᵥ b := by
      rw [← mulVec_mulVec, hx, ← mulVec_mulVec, residual R d A h b,
          mulVec_sub, mulVec_smul, hJ, smul_zero, sub_zero]
    rw [← mulVec_mulVec, ← mulVec_mulVec, ← projected, mulVec_mulVec _ S, hinv,
        one_mulVec, hx]
  exact Matrix.ext_of_mulVec_single fun i => action _

/-- The first trace loss is the numerator of the negative logarithmic
derivative of dᵀRd, divided by dᵀRd. -/
theorem lost_first :
    trace R - trace (closed R d) = (d ⬝ᵥ ((R^2) *ᵥ d)) / (d ⬝ᵥ (R *ᵥ d)) := by
  rw [closed, mul_vecMulVec, vecMulVec_mul, trace_sub, trace_smul, smul_eq_mul,
      trace_vecMulVec, dotProduct_comm (R *ᵥ d) (d ᵥ* R), ← dotProduct_mulVec,
      mulVec_mulVec, pow_two]
  ring

/-- An isometric choice of basis on the surviving subspace does not change
the trace of the square, including the zero extension to the open space. -/
theorem embedded_trace {κ : Type*} [Fintype κ] [DecidableEq κ]
    (J : Matrix ι κ K) (S : Matrix κ κ K) (h : Jᵀ * J = 1) :
    trace ((J * S * Jᵀ)^2) = trace (S^2) := by
  rw [pow_two, pow_two, ← Matrix.mul_assoc, ← Matrix.mul_assoc, Matrix.mul_assoc (J * S) Jᵀ,
      h, Matrix.mul_one, Matrix.mul_assoc J, trace_mul_comm, ← Matrix.mul_assoc, h,
      Matrix.one_mul]

/-- The measured trace loss for a single removed direction.
The closed inverse uses dᵀR on the right, hence no adjoint assumption. -/
theorem lost_trace :
    trace (R^2) - trace ((closed R d)^2) =
      2 * (d ⬝ᵥ ((R^3) *ᵥ d)) / (d ⬝ᵥ (R *ᵥ d)) -
      ((d ⬝ᵥ ((R^2) *ᵥ d)) / (d ⬝ᵥ (R *ᵥ d)))^2 := by
  let u := R *ᵥ d
  let v := d ᵥ* R
  let g := d ⬝ᵥ u
  let P := g⁻¹ • vecMulVec u v
  have hc : closed R d = R - P := by
    rw [closed, mul_vecMulVec, vecMulVec_mul]
  have h₂ : v ⬝ᵥ u = d ⬝ᵥ ((R^2) *ᵥ d) := by
    rw [show v = d ᵥ* R by rfl, ← dotProduct_mulVec, pow_two, ← mulVec_mulVec]
  have h₃ : trace (R * P) = g⁻¹ * (d ⬝ᵥ ((R^3) *ᵥ d)) := by
    dsimp [P]
    rw [mul_smul_comm, mul_vecMulVec, trace_smul, smul_eq_mul, trace_vecMulVec,
        dotProduct_comm, show v = d ᵥ* R by rfl, ← dotProduct_mulVec, pow_succ', pow_two,
        ← mulVec_mulVec, ← mulVec_mulVec]
  have h₄ : trace (P * P) = g⁻¹ * (g⁻¹ * ((d ⬝ᵥ ((R^2) *ᵥ d))^2)) := by
    dsimp [P]
    rw [smul_mul_assoc, mul_smul_comm, trace_smul, trace_smul, smul_eq_mul, smul_eq_mul,
        vecMulVec_mul_vecMulVec, trace_vecMulVec, dotProduct_smul, smul_eq_mul,
        dotProduct_comm u v, h₂, pow_two (d ⬝ᵥ ((R^2) *ᵥ d))]
  rw [hc, pow_two R, pow_two, sub_mul, mul_sub, mul_sub, trace_sub, trace_sub, trace_sub,
      trace_mul_comm P R, h₃, h₄, ← pow_two R]
  change _ = 2 * _ / g - (_ / g)^2
  ring

assert_no_sorry closed_apply
assert_no_sorry kills
assert_no_sorry constrained
assert_no_sorry residual
assert_no_sorry inverse_on
assert_no_sorry lift_inverse
assert_no_sorry lost_first
assert_no_sorry embedded_trace
assert_no_sorry lost_trace
end ReciprocalSeam.ReturnArea
