import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

open scoped BigOperators

namespace MamenasVisser.ConvexShell

/-- The action on the 30 edges is transitive. Any invariant scalar differential
    has identical partial derivatives at a symmetric point. -/
theorem uniform_edge_covector {G E : Type*} (act : G → E → E) (d : E → ℝ)
    (trans : ∀ i j, ∃ g, act g i = j) (invar : ∀ g i, d (act g i) = d i)
    (i j : E) : d i = d j := by
  obtain ⟨g, hg⟩ := trans i j
  rw [← hg, invar]

/-- Uniform dilation calibrates the two common edge derivatives.  Every
    tangent of the 30 measured lengths then obeys this finite relation. -/
theorem regular_shell_response (A V ell da dv : ℝ) (x : Fin 30 → ℝ)
    (hA : 30 * ell * da = 2 * A) (hV : 30 * ell * dv = 3 * V) :
    3 * V * (∑ i, da * x i) = 2 * A * (∑ i, dv * x i) := by
  calc
    _ = (3 * V) * (da * ∑ i, x i) := by simp only [Finset.mul_sum]
    _ = (2 * A) * (dv * ∑ i, x i) := by rw [← hA, ← hV]; ring
    _ = _ := by simp only [Finset.mul_sum]

theorem fixed_volume_area_derivative (A V sA sV : ℝ) (positive : V ≠ 0)
    (response : 3 * V * sA = 2 * A * sV) (fixed : sV = 0) : sA = 0 := by
  rw [fixed, mul_zero] at response
  rcases mul_eq_zero.mp response with h | h
  · exact False.elim ((mul_ne_zero (by norm_num) positive) h)
  · exact h

/-- First-sector overlap with a native neighbour prepared at one quarter. -/
noncomputable def sectorOverlap (s : ℝ) : ℝ := 3 / 4 - s / 2

/-- Independently adjustable isotropic admixture in the source triplets. -/
noncomputable def matchedAdmixture (s : ℝ) : ℝ := 1 - 10 * (1 / 3 - (31 / 192) / sectorOverlap s)

/-- All five source links have the same overlap, identically along the transfer.
The six-outcome spectral distribution still changes. -/
theorem matched_native_overlap (s : ℝ) (h : sectorOverlap s ≠ 0) :
    sectorOverlap s * (1 / 3 - (1 / 10) * (1 - matchedAdmixture s)) = 31 / 192 := by
  unfold matchedAdmixture
  field_simp [h]
  ring

theorem reference_material : matchedAdmixture (1 / 4) = 1 / 4 := by
  norm_num [matchedAdmixture, sectorOverlap]

end MamenasVisser.ConvexShell

assert_no_sorry MamenasVisser.ConvexShell.uniform_edge_covector
assert_no_sorry MamenasVisser.ConvexShell.regular_shell_response
assert_no_sorry MamenasVisser.ConvexShell.fixed_volume_area_derivative
assert_no_sorry MamenasVisser.ConvexShell.matched_native_overlap
assert_no_sorry MamenasVisser.ConvexShell.reference_material
