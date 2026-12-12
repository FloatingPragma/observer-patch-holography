import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra in NOTE.md. Calibration, Fourier limits, translations
and the simultaneous exchange generator are physical hypotheses. -/
namespace ReciprocalSeam.Mobile
open Finset

/-- Net outflow of the measured label. -/
theorem transport (x : ℕ → ℝ) (n : ℕ) (w : ℝ) :
    ∑ i ∈ range n, w * (x (i+1) - x i) = w * (x n - x 0) := by
  rw [← Finset.mul_sum, Finset.sum_range_sub]

theorem transit (x f : ℕ → ℝ) (n : ℕ) (w : ℝ)
    (coherent : ∀ i < n, f i = w) :
    ∑ i ∈ range n, f i * (x (i+1) - x i) = w * (x n - x 0) := by
  rw [← transport x n w]
  exact Finset.sum_congr rfl fun i hi => by rw [coherent i (mem_range.mp hi)]

/-- Signed response after subtracting the blank. -/
theorem response (p d : ℕ → ℝ) (n : ℕ) (same : d n = d 0) :
    -(∑ i ∈ range n, (d (i+1) - d i) * p i) =
    ∑ i ∈ range n, (d (i+1) - d i) * (1 - p i) := by
  simp_rw [mul_sub, mul_one]
  rw [sum_sub_distrib, sum_range_sub, same, sub_self, zero_sub]

/-- The same real one-turn reading gives two and three turns. -/
theorem harmonics (c u : ℝ) (read : u = 1 - c) :
    1 - (2*c^2 - 1) = 2*u*(2-u) ∧
    1 - (4*c^3 - 3*c) = u*(3-2*u)^2 := by
  rw [read]
  constructor <;> ring

/-- A discrete law for a common shift of the intensity between all
the edges and a first difference. No estimate of the slope is assumed
in the centring identity. -/
theorem gradient {I : Type*} [Fintype I] (d x err : I → ℝ) (b t : ℝ)
    (zero : ∑ i, d i = 0) :
    ∑ i, d i * (b - t*x i + err i) =
    -t*(∑ i, d i*x i) + ∑ i, d i * err i := by
  simp_rw [mul_add, mul_sub]
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, zero, zero_mul, zero_sub,
      Finset.mul_sum]
  congr 1
  rw [← sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- Eliminating the source and the fixed common aperture normalization. -/
theorem link (Y X s a b : ℝ) (release : Y = a*s) (angle : X = b*s) :
    b*Y = a*X := by rw [release, angle]; ring

theorem control (m n w k x y h z : ℝ)
    (balanced : w = k*x + (1-k)*y) (equal : m = n)
    (kick : h = w+m*z) : h = k*(x+n*z)+(1-k)*(y+n*z) := by
  rw [kick,balanced,equal]
  ring

assert_no_sorry transit
assert_no_sorry response
assert_no_sorry harmonics
assert_no_sorry gradient
assert_no_sorry link
assert_no_sorry control
end ReciprocalSeam.Mobile
