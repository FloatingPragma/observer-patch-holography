import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailGlue

/-- A normal action tested on one nonzero side fixes the sign. -/
theorem normal (h r : ℝ) (side : h ≠ 0) (comparison : r*h = -h) :
    r = -1 := by
  apply mul_right_cancel₀ side
  simpa using comparison

/-- Projecting the same displacement after a second reflection cancels it. -/
theorem reciprocal (p h : ℝ) :
    p+h + (-p + -h) = 0 := by ring

/-- Equality of the two normal increments is the entire loop test. -/
theorem close (a b h : ℝ) (side : h ≠ 0) :
    a*h-b*h=0 ↔ a=b := by
  rw [sub_eq_zero]
  exact ⟨mul_right_cancel₀ side, fun e => by rw [e]⟩

/-- Changing one of the two signs separates the two squared ranges. -/
theorem change (p h c : ℝ) (height : h^2=(1-c)/2) :
    p+(h- -h)^2 - (p+(h-h)^2)=2*(1-c) := by nlinarith

/-- Successive positions between parallel sheets. -/
theorem two_sheets (i j k : ℤ) (a : i+j+k=0 ∨ i+j+k=1) :
    (i+j+k)*(i+j+k-1) = 0 := by
  rcases a with h|h <;> rw [h] <;> norm_num

/-- Any consistent choice of unit level changes preserves each squared step. -/
theorem fold (p h a b : ℝ) (step : a-b=1 ∨ a-b= -1) :
    p + ((a-b)*h)^2 = p+h^2 := by
  rcases step with h|h <;> rw [h] <;> ring

/-- Compare a scalar component along an arbitrary finite path. -/
def total {α : Type} (x : α → ℝ) (i : α) : List α → ℝ
  | [] => 0
  | j :: rest => x j - x i + total x j rest

def finish {α : Type} (i : α) : List α → α
  | [] => i
  | j :: rest => finish j rest

theorem path_sum {α : Type} (x : α → ℝ) (i : α) (trail : List α) :
    total x i trail = x (finish i trail) - x i := by
  induction trail generalizing i with
  | nil => simp [total, finish]
  | cons j rest ih =>
    rw [total, finish, ih]
    ring

assert_no_sorry normal
assert_no_sorry reciprocal
assert_no_sorry close
assert_no_sorry change
assert_no_sorry two_sheets
assert_no_sorry fold
assert_no_sorry path_sum

end ReciprocalSeamV4.RailGlue
