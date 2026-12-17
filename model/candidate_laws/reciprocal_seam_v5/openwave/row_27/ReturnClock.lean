import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Tactic.Ring

/-! Clock on a monitored return. The outside block M acts on the
    unreturned alternatives. The fresh outside column is b. Unitarity
    gives the row identity below. An accessible wing has vanishing tail.
    No spacetime metric or conversion from visits to seconds is used. -/

namespace V5World.ReturnClock

open Matrix Filter Topology
open scoped ComplexConjugate BigOperators

variable {ι : Type} [Fintype ι] [DecidableEq ι]
variable (M : Matrix ι ι ℂ) (b : Matrix ι Unit ℂ)

noncomputable def survival (n : ℕ) : ℂ := trace ((M^n * b) * (M^n * b)ᴴ)
noncomputable def outside (n : ℕ) : ℂ := trace (M^n * (M^n)ᴴ)

theorem drop (rows : b * bᴴ = 1 - M * Mᴴ) (n : ℕ) :
    survival M b n = outside M n - outside M (n+1) := by
  unfold survival outside
  rw [conjTranspose_mul, ← Matrix.mul_assoc, Matrix.mul_assoc (M^n) b,
      rows, Matrix.mul_sub, Matrix.mul_one, Matrix.sub_mul, trace_sub,
      pow_succ, conjTranspose_mul]
  simp only [Matrix.mul_assoc]

/-- Truncated mean. The first appointment is counted even on a prompt hit. -/
theorem clock (rows : b * bᴴ = 1 - M * Mᴴ) (N : ℕ) :
    1 + ∑ j ∈ Finset.range N, survival M b j =
    1 + (Fintype.card ι : ℂ) - outside M N := by
  induction N with
  | zero =>
    simp [outside]
  | succ n ih =>
    rw [Finset.sum_range_succ, ← add_assoc, ih, drop M b rows]
    ring

theorem mean (rows : b * bᴴ = 1 - M * Mᴴ)
    (tail : Tendsto (outside M) atTop (𝓝 0)) :
    Tendsto (fun N => 1 + ∑ j ∈ Finset.range N, survival M b j)
      atTop (𝓝 (1 + (Fintype.card ι : ℂ))) := by
  simp_rw [clock M b rows]
  simpa using (tendsto_const_nhds (x := 1 + (Fintype.card ι : ℂ))
    (f := atTop (α := ℕ))).sub tail

/-- Relative electric phase on an unbiased release with charge difference q. -/
theorem balanced (q d : ℝ) (balanced : (2-q)^2 = (2:ℝ)^2) :
    (2+d-q)^2 - (2+d)^2 = -2*d*q := by
  have h : q^2 - 4*q = 0 := by linarith
  linarith

end V5World.ReturnClock
