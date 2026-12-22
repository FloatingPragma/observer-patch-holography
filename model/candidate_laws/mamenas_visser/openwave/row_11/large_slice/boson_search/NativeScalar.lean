import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.NativeScalar

abbrev Triplet := Fin 3 → ℝ

/-- Coefficient matrix of the two independently prepared real triplets. -/
noncomputable def productPair (u v : Triplet) : Matrix (Fin 3) (Fin 3) ℝ :=
  fun i j => u i * v j

/-- Squared projection on the unit diagonal trace tag. -/
noncomputable def scalarProbability (u v : Triplet) : ℝ :=
  (productPair u v).trace ^ 2 / 3

/-- The calibrated negative SWAP sign of two normalized real product stocks. -/
noncomputable def minusProbability (u v : Triplet) : ℝ :=
  (1 - (∑ i, u i * v i) ^ 2) / 2

theorem native_trace_from_swap (u v : Triplet) :
    scalarProbability u v = (1 - 2 * minusProbability u v) / 3 := by
  change (∑ i, u i * v i) ^ 2 / 3 = (1 - 2 * ((1 - (∑ i, u i * v i) ^ 2) / 2)) / 3
  ring

theorem product_trace_bound (u v : Triplet) (h : 0 ≤ minusProbability u v) :
    scalarProbability u v ≤ 1 / 3 := by
  rw [native_trace_from_swap]
  linarith

end OPH.MamenasVisser.NativeScalar
