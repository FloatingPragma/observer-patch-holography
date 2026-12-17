import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Algebra for the separated-laboratory obstruction in section 22 of the
Yang--Mills supplement. The analytic passage to semigroups is separate. -/
namespace ReciprocalSeamV4.SeparatedRepair

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- B kills every vector in the A-orbit when it kills w and commutes with A. -/
theorem killed_orbit (A B : V →ₗ[ℝ] V) (w : V)
    (h : ∀ x, B (A x) = A (B x)) (hw : B w = 0) (n : ℕ) :
    B (A^[n] w) = 0 := by
  induction n with
  | zero => exact hw
  | succ n ih =>
    rw [Function.iterate_succ_apply', h, ih, map_zero]

/-- An unobserved update can be removed at every order in the transfer. -/
theorem orbit (A B : V →ₗ[ℝ] V) (w : V)
    (h : ∀ x, B (A x) = A (B x)) (hw : B w = 0) (n : ℕ) :
    (⇑(A+B))^[n] w = A^[n] w := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, LinearMap.add_apply,
      killed_orbit A B w h hw, add_zero, Function.iterate_succ_apply']

/-- Every nonconstant coefficient is invisible to the left reading. -/
theorem invisible (A B : V →ₗ[ℝ] V) (w : V) (v : V →ₗ[ℝ] ℝ)
    (h : ∀ x, B (A x) = A (B x)) (hw : B w = 0) (hv : ∀ x, v (A x) = 0)
    (n : ℕ) : v ((⇑(A+B))^[n+1] w) = 0 := by
  rw [orbit A B w h hw, Function.iterate_succ_apply', hv]

/-- Each of four cross readings can carry its own approximation error. -/
theorem contrast_floor (q r s t q' r' s' t' ε κ : ℝ)
    (a : q - q' ≤ ε) (b : r' - r ≤ ε) (c : s' - s ≤ ε) (d : t - t' ≤ ε)
    (h : q'-r'-s'+t' ≤ (3/4)*κ) :
    (4/3)*(q-r-s+t-4*ε) ≤ κ := by linarith

assert_no_sorry killed_orbit
assert_no_sorry orbit
assert_no_sorry invisible
assert_no_sorry contrast_floor
end ReciprocalSeamV4.SeparatedRepair
