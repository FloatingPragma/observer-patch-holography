import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Data.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

open Matrix
open scoped BigOperators
namespace MamenasVisser.PhysicalBoundary

/-- An off-diagonal difference killed by the sector projector vanishes in
each individual native outcome, with arbitrary later observations and ancilla. -/
theorem booked_cross_block {ι : Type*} [Fintype ι] (P W D : Matrix ι ι ℂ)
    (self : P.conjTranspose=P) (zero : P*D*P=0) :
    (W*P)*D*(W*P).conjTranspose=0 := by
  rw [Matrix.conjTranspose_mul,self]
  calc
    _ = W * (P*D*P) * W.conjTranspose := by simp only [Matrix.mul_assoc]
    _ = 0 := by rw [zero]; simp

/-- A native booking preserves the isotropic conditional triplet at every
amplitude and contrast whenever W commutes with its sector projector. -/
theorem fixed_triplet {ι : Type*} [Fintype ι] [DecidableEq ι] (P W : Matrix ι ι ℂ)
    (commute : W*P=P*W) (unitary : W*W.conjTranspose=1) :
    W*P*W.conjTranspose=P := by
  rw [commute,Matrix.mul_assoc,unitary,Matrix.mul_one]

theorem marginal_unseen_tag {ι : Type*} [Fintype ι] (weights answer p q : ι → ℝ) :
    (∑ i, weights i*(p i*answer i+(1-p i)*answer i)) =
    ∑ i, weights i*(q i*answer i+(1-q i)*answer i) := by
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- Iteration can include adaptive classical records and a quantum memory
in X. A common initial accessible state and update give equality at all times. -/
theorem adaptive_indistinguishability {X : Type*} (u v : ℕ → X) (step : ℕ → X → X)
    (start : u 0=v 0) (left : ∀ n, u (n+1)=step n (u n))
    (right : ∀ n, v (n+1)=step n (v n)) : ∀ n, u n=v n := by
  intro n
  induction n with
  | zero => exact start
  | succ n ih => rw [left,right,ih]

theorem finite_area_floor (S₁ S₂ A₁ A₂ bound price e : ℝ)
    (area : A₁=A₂) (first : |S₁+price*A₁-bound|≤e) (second : |S₂+price*A₂-bound|≤e) :
    |S₁-S₂|≤2*e := by
  rw [area] at first
  have h := abs_sub (S₁+price*A₂-bound) (S₂+price*A₂-bound)
  have h₀ : (S₁+price*A₂-bound)-(S₂+price*A₂-bound)=S₁-S₂ := by ring
  rw [h₀] at h
  linarith

theorem fixed_area_source (η : ℝ) :
    -Real.log 3 + η*0 ≠ 0 := by
  have h := Real.log_pos (show (1:ℝ)<3 by norm_num)
  simp only [mul_zero,add_zero,ne_eq,neg_eq_zero]; exact h.ne'

/-- For a four-tag parity-symmetric density, probabilities on opposite
parity have equal weights and the degeneracy contributes log 2. -/
theorem hidden_pair_entropy (r : ℝ) (h : 0<r) (g : 0<1-r) :
  -2*(r/2)*Real.log (r/2) - 2*((1-r)/2)*Real.log ((1-r)/2) =
  Real.log 2 -r*Real.log r-(1-r)*Real.log (1-r) := by
  rw [Real.log_div h.ne' (by norm_num),Real.log_div g.ne' (by norm_num)]
  ring

end MamenasVisser.PhysicalBoundary
assert_no_sorry MamenasVisser.PhysicalBoundary.booked_cross_block
assert_no_sorry MamenasVisser.PhysicalBoundary.fixed_triplet
assert_no_sorry MamenasVisser.PhysicalBoundary.marginal_unseen_tag
assert_no_sorry MamenasVisser.PhysicalBoundary.adaptive_indistinguishability
assert_no_sorry MamenasVisser.PhysicalBoundary.finite_area_floor
assert_no_sorry MamenasVisser.PhysicalBoundary.fixed_area_source
assert_no_sorry MamenasVisser.PhysicalBoundary.hidden_pair_entropy
assert_no_sorry OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
