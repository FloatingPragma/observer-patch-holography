import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional finite transfer of a shell sign from two ordinary calibrations.
The proper shell survey, component maps and their errors are inputs. -/

namespace ReciprocalSeam.ShellSigns
open Finset
variable {α : Type}

theorem transfer {u v r e c : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hc : 0 ≤ c) (cal : c * (u + v) - r ≤ e) : -e ≤ r := by
  linarith [mul_nonneg hc (add_nonneg hu hv)]

/-- Allow a different lower error at every cell. -/
theorem budget (s : Finset α) (w r e : α → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (lo : ∀ i ∈ s, -e i ≤ r i)
    {d : ℝ} (moment : ∑ i ∈ s, w i * r i ≤ d)
    (j : α) (hj : j ∈ s) :
    w j * (r j + e j) ≤ d + ∑ i ∈ s, w i * e i := by
  have h : ∀ i ∈ s, 0 ≤ w i * (r i + e i) := by
    intro i hi
    exact mul_nonneg (hw i hi) (by linarith [lo i hi])
  have hj' := single_le_sum h hj
  simp only [mul_add, sum_add_distrib] at hj'
  rw [mul_add]
  exact hj'.trans (add_le_add_left moment _)

/-- The weights are strictly positive only inside the open annulus. -/
theorem vanishes (s : Finset α) (w r : α → ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (moment : ∑ i ∈ s, w i * r i = 0) (j : α) (hj : j ∈ s) :
    r j = 0 := by
  have u := single_le_sum (f := fun i => w i * r i)
    (fun i hi => mul_nonneg (hw i hi).le (hr i hi)) hj
  rw [moment] at u
  exact (hr j hj).eq_or_lt.elim Eq.symm fun h =>
    False.elim ((mul_pos (hw j hj) h).not_ge u)

theorem pair {rho p u v a b : ℝ}
    (r : rho = (u + v) / 3) (n : rho + p = (a + b) / 6)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ rho ∧ 0 ≤ rho + p := by
  constructor <;> linarith

/-- Energy and flux discrepancies in the same cell suffice. The head
and tail of each pulse are compared in one physical orientation. -/
theorem boost_gaps {r p j x y : ℝ}
    (ex : x = (25*r + 9*p - 30*j)/16 - r)
    (fy : y = (34*j - 15*(r+p))/16 - j) :
    r+p+2*j = -8*(x+y)/3 ∧ r+p-2*j = 2*(x-y)/3 := by
  constructor <;> linarith

theorem trace_gap {r p j x y : ℝ}
    (ex : x = (25*r + 9*p - 30*j)/16 - 4*r)
    (fy : y = (34*j - 15*(r+p))/16 - 4*j) :
    r-p = -2*(x-y)/3 := by
  linarith

theorem signs {r p j a b d : ℝ} (forward : r+p+2*j = a/3)
    (backward : r+p-2*j = b/3) (trace : r-p = 2*d/3)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d) :
    0 ≤ r ∧ 0 ≤ r+p := by
  constructor <;> linarith

assert_no_sorry boost_gaps
assert_no_sorry trace_gap
assert_no_sorry signs
assert_no_sorry transfer
assert_no_sorry budget
assert_no_sorry vanishes
assert_no_sorry pair

end ReciprocalSeam.ShellSigns
