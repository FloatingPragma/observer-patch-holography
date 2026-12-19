import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of a proposed normal-frame balance and two
Hamiltonian constraints. The continuum equations, slice identification
and calibration of the records are hypotheses. -/

namespace Shuttle.Comoving

/-- Q is input, W work done, F outward flux and L the lapse-gradient
term. For synchronous normal observers L vanishes. -/
theorem closed (E₀ E₁ Q W F L : ℝ)
    (balance : E₁ - E₀ = Q - W - F - L) (sync : L = 0)
    (noInput : Q ≤ 0) (work : 0 ≤ W) (noInflow : 0 ≤ F) :
    E₁ ≤ E₀ := by linarith

/-- X is the calibrated field reading, H the remaining energy apart
from the rest terms. Both sign counts and rest prices stay fixed. -/
theorem funding (p n : ℕ) (u v X₀ X₁ H₀ H₁ E₀ E₁ Q W F L : ℝ)
    (start : E₀ = X₀ + p*u + n*v + H₀) (finish : E₁ = X₁ + p*u + n*v + H₁)
    (balance : E₁ - E₀ = Q - W - F - L) :
    X₁ - X₀ = H₀ - H₁ + Q - W - F - L := by linarith

/-- A measured lower limit survives all nonnegative work and export. -/
theorem draw (D X₀ X₁ H₀ H₁ Q W F L : ℝ)
    (paid : X₁ - X₀ = H₀ - H₁ + Q - W - F - L)
    (measured : D ≤ X₁ - X₀) (sync : L = 0) (noInput : Q ≤ 0)
    (work : 0 ≤ W) (noInflow : 0 ≤ F) : D ≤ H₀ - H₁ := by linarith

/-- On a pooled reading, transfer only the bound for that pool. -/
theorem pool {ι : Type*} (s : Finset ι) (w gain debit : ι → ℝ) (D : ℝ)
    (weights : ∀ i ∈ s, 0 ≤ w i) (paid : ∀ i ∈ s, gain i ≤ debit i)
    (measured : D ≤ ∑ i ∈ s, w i * gain i) :
    D ≤ ∑ i ∈ s, w i * debit i :=
  measured.trans (Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (paid i hi) (weights i hi))

/-- In an orthonormal principal frame x, y and z are the principal
curvatures, and k is their sum. -/
theorem traceSplit (x y z k : ℝ) (trace : k = x+y+z) :
    k^2 - (x^2+y^2+z^2) =
      (2/3)*k^2 - ((x-k/3)^2 + (y-k/3)^2 + (z-k/3)^2) := by
  rw [trace]
  ring

/-- R, B and A are integrals of spatial curvature, squared trace
and squared trace-free curvature. V is proper volume, c = 16πG. -/
theorem cuts (R₀ R₁ B₀ B₁ A₀ A₁ E₀ E₁ V₀ V₁ c Λ : ℝ)
    (start : R₀ + (2/3)*B₀ - A₀ = c*E₀ + 2*Λ*V₀)
    (finish : R₁ + (2/3)*B₁ - A₁ = c*E₁ + 2*Λ*V₁) :
    R₁ - R₀ = c*(E₁-E₀) + 2*Λ*(V₁-V₀) - (2/3)*(B₁-B₀) + (A₁-A₀) := by
  linarith

/-- Two changes with the same independent terms. Y collects energy
outside the reading. Equal Y changes are essential here. -/
theorem matched (R R' X X' Y Z c D : ℝ) (coupling : 0 < c)
    (first : R = c*(X + Y) + Z) (second : R' = c*(X' + Y) + Z)
    (measured : D ≤ X - X') : c*D ≤ R - R' := by
  linarith [mul_le_mul_of_nonneg_left measured coupling.le]

assert_no_sorry closed
assert_no_sorry funding
assert_no_sorry draw
assert_no_sorry pool
assert_no_sorry traceSplit
assert_no_sorry cuts
assert_no_sorry matched
#print axioms funding
#print axioms pool
#print axioms cuts
#print axioms matched

end Shuttle.Comoving
