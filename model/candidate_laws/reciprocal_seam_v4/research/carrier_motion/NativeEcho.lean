import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Geometry of the two anonymous threshold readings.
Finite archive, calibration and channel checks are in native_echo.py. -/
namespace ReciprocalSeamV4.NativeEcho

/-- Count the weak marks on a cut from the flux residue.
The instrument records only this function, before any order is written. -/
theorem coarse (k F upper lower : ℤ)
    (load : k - F = upper + 4 * lower)
    (lo : 0 ≤ upper + lower) (hi : upper + lower ≤ 2) :
    (k - F) % 3 = upper + lower := by omega

/-- In either orientation the command reports a prefix relative to home.
The answers agree after translation by the sum of all steps. -/
theorem reverse (T : Type*) (g : T → ℝ) (s : Finset T) (pass : T → ℝ) :
    ∑ i ∈ s, (pass i - 1) * g i =
      ∑ i ∈ s, pass i * g i - ∑ i ∈ s, g i := by
  simp_rw [sub_mul, one_mul, Finset.sum_sub_distrib]

/-- Per-component energy and the endpoint error bound pass to the
centre and signed half-difference with no enlargement. -/
theorem powers (x y u v : ℝ) :
    ((x+y)/2-(u+v)/2)^2 + ((x-y)/2-(u-v)/2)^2 =
    ((x-u)^2+(y-v)^2)/2 := by ring

/-- Two endpoint errors cost at most twice the radius per step. -/
theorem unique {T : Type*} (d : T → T → ℝ)
    (tri : ∀ x y z, d x z ≤ d x y + d y z)
    (s : Set T) (e : ℝ)
    (sep : ∀ x ∈ s, ∀ y ∈ s, x ≠ y → 4*e < d x y)
    (x y z : T) (hx : x ∈ s) (hy : y ∈ s)
    (h : d x z ≤ 2*e) (k : d z y ≤ 2*e) : x = y := by
  by_contra ne
  linarith [tri x z y, sep x hx y hy ne]

/-- Position sufficiency implies that the exchange displacement u is
nonzero. Two independent later projected displacements force a third
direction for any affine centre readout, without a choice of depth scale. -/
theorem projection {E F : Type*} [AddCommGroup E] [Module ℝ E]
    [AddCommGroup F] [Module ℝ F] (P : E →ₗ[ℝ] F) (u v w : E)
    (hu : u ≠ 0) (blind : P u = 0)
    (axes : ∀ b c : ℝ, b • P v + c • P w = 0 → b = 0 ∧ c = 0)
    (a b c : ℝ) (rel : a • u + b • v + c • w = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 := by
  have h := congrArg P rel
  simp only [map_add, map_smul, blind, smul_zero, zero_add, map_zero] at h
  obtain ⟨rfl, rfl⟩ := axes b c h
  simp only [zero_smul, add_zero] at rel
  refine ⟨?_, rfl, rfl⟩
  by_contra ha
  apply hu
  calc
    u = (a⁻¹ * a) • u := by rw [inv_mul_cancel₀ ha, one_smul]
    _ = 0 := by rw [mul_smul, rel, smul_zero]

/-- Planar centres are identical under exchange when the outer
steps agree. This statement is coordinatewise. -/
theorem centres (a u v : ℝ) :
    ((a+u)+(a+u+v))/2 = (a+(a+u+v+u))/2 := by ring

/-- Correct both endpoint offsets with the self reading. On a straight
three-point standard the combination of the eight signed terms vanishes. -/
theorem collinear (a b c u v w p q r : ℝ) :
    (a*p+u+b) + (a*p+v+c) + (a*q+v+w) + (a*q+r+b) -
    (a*(p+q)+u+w) - (a*(p+q)+r+c) - 2*(v+b) = 0 := by ring

/-- The recorded intervals on the same clock violate additivity even
after the eight terms (counting multiplicity) each move by 0.62. -/
theorem mismatch (via direct e : ℝ) (first : 15282/1000 < via)
    (last : direct < 10315/1000) (fit : via - direct ≤ 8*e) :
    62/100 < e := by linarith

assert_no_sorry collinear
assert_no_sorry mismatch
assert_no_sorry coarse
assert_no_sorry reverse
assert_no_sorry powers
assert_no_sorry unique
assert_no_sorry projection
assert_no_sorry centres
end ReciprocalSeamV4.NativeEcho
