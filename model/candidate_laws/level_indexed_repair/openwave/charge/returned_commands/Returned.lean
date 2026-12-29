import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.RingTheory.RootsOfUnity.PrimitiveRoots
import Mathlib.Tactic

/-! Finite tests of a phase coupled to two physically qualified unitary
commands. Receipt counts do not enter a visibility in these lemmas. -/
namespace OPH.ReturnedCommands

/-- u = 4p(1-p), v = sin²(Δ/2). The two expressions on the left and right
use the one- and three-pulse coherent visibility magnitudes squared. -/
theorem two_phase_cubic (u v : ℝ) (hu : 0 ≤ u) (hu' : u ≤ 1)
    (hv : 0 ≤ v) (small : 1-u*v ≤ 1/4) :
    1-u*v*(3-4*v)^2 ≤ (1-u*v)*(3-4*(1-u*v))^2 := by
  have mono : u*v ≤ v := by simpa using (mul_le_mul_of_nonneg_right hu' hv)
  have sign : 0 ≤ 2*u*v+2*v-3 := by linarith
  have factor : (1-u*v)*(3-4*(1-u*v))^2 - (1-u*v*(3-4*v)^2) =
      8*u*v^2*(1-u)*(2*u*v+2*v-3) := by ring
  have : 0 ≤ 8*u*v^2*(1-u)*(2*u*v+2*v-3) := by
    have h : 0 ≤ 1-u := by linarith
    positivity
  linarith

/-- Equal occupation of the two modes attains the upper bound. -/
theorem sharp (v : ℝ) :
    1-v*(3-4*v)^2 = (1-v)*(3-4*(1-v))^2 := by ring

/-- If all states in the d-dimensional closed response give the same
primitive kth-root crossed-order phase, k divides the dimension. -/
theorem dimension {d k : ℕ} (z : ℂ) (root : IsPrimitiveRoot z k)
    (A B : Matrix (Fin d) (Fin d) ℂ) (nonsingular : (A*B).det ≠ 0)
    (crossed : B*A = z • (A*B)) : k ∣ d := by
  apply root.dvd_of_pow_eq_one
  apply mul_right_cancel₀ nonsingular
  calc
    z^d * (A*B).det = (z • (A*B)).det := by rw [Matrix.det_smul, Fintype.card_fin]
    _ = (B*A).det := by rw [crossed]
    _ = 1*(A*B).det := by rw [one_mul, Matrix.det_mul_comm]

end OPH.ReturnedCommands
