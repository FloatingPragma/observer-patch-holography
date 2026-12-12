import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

/-! Extract the linear coefficient of a finite average over independent source
bookings. The tape can have arbitrary dynamics after two or more hits. -/
namespace ReciprocalSeam.Gateway.SourceRate
set_option autoImplicit false
open Polynomial

noncomputable def trial : List ℕ → (List ℕ → ℝ) → Polynomial ℝ
  | [], f => C (f [])
  | n :: t, f => trial t f + X * (trial t (fun l => f (n::l)) - trial t f)

theorem blank (t : List ℕ) (f : List ℕ → ℝ) : (trial t f).coeff 0 = f [] := by
  induction t generalizing f <;> simp [trial, *]

theorem rate (t : List ℕ) (f : List ℕ → ℝ) :
    (trial t f).coeff 1 = (t.map fun n => f [n] - f []).sum := by
  induction t generalizing f with
  | nil => simp [trial]
  | cons n t ih =>
    rw [trial, coeff_add, coeff_X_mul, coeff_sub, blank, blank, ih]
    simp only [List.map_cons, List.sum_cons, add_comm]

theorem equalWork (a b work : ℝ) (hne : a ≠ b) :
    ¬ ∃ g : ℝ, a = g * work ∧ b = g * work := by
  rintro ⟨g, ha, hb⟩
  exact hne (ha.trans hb.symm)

assert_no_sorry rate
assert_no_sorry equalWork
end ReciprocalSeam.Gateway.SourceRate
