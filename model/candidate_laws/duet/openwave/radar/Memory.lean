import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Memory required by repeated payment records

After launch via 1, q k is the probability of observing k consecutive
copies of the payment word 1 → 5 → 1. A proposed stationary linear
description uses one fixed matrix T for this word. The bound concerns
its linear dimension. The probabilities and a nonzero determinant
must be established independently on the chosen preparation.
-/

namespace OPH.Duet.Memory

noncomputable section

variable {m n : ℕ} {q : ℕ → ℂ}
variable {a : Matrix (Fin 1) (Fin m) ℂ} {T : Matrix (Fin m) (Fin m) ℂ}
  {b : Matrix (Fin m) (Fin 1) ℂ}

def hankel (q : ℕ → ℂ) (n : ℕ) : Matrix (Fin n) (Fin n) ℂ :=
  Matrix.of fun i j => q (i.val + j.val + 1)

/-- Only lengths 1 through 2n−1 are used. -/
def Fits (q : ℕ → ℂ) (n : ℕ) (a : Matrix (Fin 1) (Fin m) ℂ)
    (T : Matrix (Fin m) (Fin m) ℂ) (b : Matrix (Fin m) (Fin 1) ℂ) : Prop :=
  ∀ k, 0 < k → k < 2*n → q k = (a * T^k * b) 0 0

theorem rank_bound (model : Fits q n a T b) : (hankel q n).rank ≤ m := by
  let L : Matrix (Fin n) (Fin m) ℂ := Matrix.of fun i j => (a * T^i.val) 0 j
  let R : Matrix (Fin m) (Fin n) ℂ := Matrix.of fun j i => (T^(i.val+1) * b) j 0
  have factor : hankel q n = L * R := by
    ext i j
    rw [hankel, Matrix.of_apply, model _ (by omega) (by omega), Nat.add_assoc,
      pow_add, ← Matrix.mul_assoc a, Matrix.mul_assoc (a * T^i.val)]
    rfl
  rw [factor]
  exact (Matrix.rank_mul_le_left L R).trans L.rank_le_width

theorem dimension (model : Fits q n a T b) (nonzero : (hankel q n).det ≠ 0) :
    n ≤ m := by
  have unit := (hankel q n).isUnit_iff_isUnit_det.mpr (isUnit_iff_ne_zero.mpr nonzero)
  have bound := rank_bound model
  rw [Matrix.rank_of_isUnit _ unit, Fintype.card_fin] at bound
  exact bound

theorem nine (model : Fits q 9 a T b) (nonzero : (hankel q 9).det ≠ 0) :
    9 ≤ m := dimension model nonzero

assert_no_sorry rank_bound
assert_no_sorry dimension
assert_no_sorry nine

end
end OPH.Duet.Memory
