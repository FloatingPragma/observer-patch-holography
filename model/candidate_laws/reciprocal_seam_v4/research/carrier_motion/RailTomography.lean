import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Algebraic pieces of the one-bin motion experiment. The interval rank
and sensitivity checks for the actual eleven-site law are in rail_tomography.py. -/
namespace ReciprocalSeamV4.RailTomography

open Module

/-- Each leaf has one visit. Conservation on the first visit leaves
the same incoming parent population for both response equations. -/
theorem leaf (e f h k u v r b : ℝ) (hr : r ≠ 0)
    (visit : e + h = f + k) (stationary : k = h)
    (left : r * h = b * e) (right : r * u = b * f) (outcome : u = v) :
    h = v := by
  have ef : e = f := by linarith
  apply mul_left_cancel₀ hr
  rw [left, ef, ← right, outcome]

/-- On perturbations invisible to the unmarked clock, a reader that
recovers eight position parameters but also sees a position-invisible
perturbation must have rank at least nine. -/
theorem nine {K V W L : Type*} [Field K]
    [AddCommGroup V] [Module K V] [FiniteDimensional K V]
    [AddCommGroup W] [Module K W] [AddCommGroup L] [Module K L]
    (positions : V →ₗ[K] W) (reader : V →ₗ[K] L)
    (rank : finrank K positions.range = 8)
    (enough : reader.ker ≤ positions.ker)
    (d : V) (dark : positions d = 0) (seen : reader d ≠ 0) :
    9 ≤ finrank K reader.range := by
  have h : reader.ker < positions.ker := by
    refine lt_of_le_of_ne enough ?_
    intro eq
    have hd : d ∈ reader.ker := eq.symm ▸ (show d ∈ positions.ker from dark)
    exact seen hd
  have := Submodule.finrank_lt_finrank_of_lt h
  have a := reader.finrank_range_add_finrank_ker
  have b := positions.finrank_range_add_finrank_ker
  omega

assert_no_sorry leaf
assert_no_sorry nine

end ReciprocalSeamV4.RailTomography
