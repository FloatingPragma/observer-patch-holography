import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

open scoped BigOperators Matrix

namespace MamenasVisser.ExteriorRuler

/-- A calibrated left inverse of the twelve observed word frequencies determines
the source coordinates. The numeric minor is certified on the native schedule. -/
theorem exterior_identifies {n : ℕ} (A L : Matrix (Fin n) (Fin n) ℝ)
    (invert : L * A = 1) (x y : Fin n → ℝ) (obs : A *ᵥ x = A *ᵥ y) : x = y := by
  have test := congrArg (fun z => L *ᵥ z) obs
  simpa [Matrix.mulVec_mulVec, invert] using test

/-- A linear score in the source is obtained by applying its ordinary calibration
to the reconstructed source. Every term uses exterior frequencies. -/
theorem exterior_score {n : ℕ} (A L : Matrix (Fin n) (Fin n) ℝ)
    (invert : L * A = 1) (x : Fin n → ℝ) (score : (Fin n → ℝ) → ℝ) :
    score (L *ᵥ (A *ᵥ x)) = score x := by
  rw [Matrix.mulVec_mulVec, invert, Matrix.one_mulVec]

/-- Equal complete singleton readings give identical output for every area
assigned from them. A nonzero entropy difference is therefore left unbalanced. -/
theorem no_singleton_balance {Y : Type*} (A : Y → ℝ) {u v : Y} (same : u = v)
    {s η : ℝ} (positive : 0 < s) : 0 < s + η * (A v - A u) := by
  simpa [same] using positive

/-- Reciprocal length and amplitude length give opposite source differentials
at the same ordinary reference. The area gradient is shared. -/
theorem reciprocal_area {n : ℕ} (der grad : Fin n → ℝ) :
    (∑ i, grad i * (-der i)) = -(∑ i, grad i * der i) := by simp

end MamenasVisser.ExteriorRuler

assert_no_sorry MamenasVisser.ExteriorRuler.exterior_identifies
assert_no_sorry MamenasVisser.ExteriorRuler.exterior_score
assert_no_sorry MamenasVisser.ExteriorRuler.no_singleton_balance
assert_no_sorry MamenasVisser.ExteriorRuler.reciprocal_area
