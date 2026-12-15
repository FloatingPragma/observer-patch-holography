import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Recover three common pulse moments from normalized aperture readings Y/(2π).
The pulse support, central clock calibration and separability of endpoint errors
are physical inputs. This checks the finite inversion and its holdout only. -/

namespace ReciprocalSeam.SixMarks

noncomputable section

abbrev Table := ℝ → ℝ → ℝ

def reading (M E P : ℝ) (u v : ℝ → ℝ) (a b : ℝ) : ℝ :=
  ((a + b)*E - P - a*b*M)/(b - a) + u a + v b

/-- The row and column labels are numerators in eighths, in increasing order. -/
def panel (M E P : ℝ) (u v : ℝ → ℝ) : Table :=
  fun i j => reading M E P u v (i/8) (j/8)

def recoverM (y : Table) : ℝ :=
  -24*y 1 5 - 60*y 1 6 + 84*y 1 7 +
   60*y 2 5            - 60*y 2 7 -
   36*y 3 5 + 60*y 3 6 - 24*y 3 7

def recoverE (y : Table) : ℝ :=
    3*y 1 5 - 45*y 1 6 + 42*y 1 7 +
   15*y 2 5            - 15*y 2 7 -
   18*y 3 5 + 45*y 3 6 - 27*y 3 7

def recoverP (y : Table) : ℝ :=
  (138*y 1 5 - 525*y 1 6 + 387*y 1 7 +
    45*y 2 5             -  45*y 2 7 -
   183*y 3 5 + 525*y 3 6 - 342*y 3 7)/16

/-- Predict the unconsulted aperture (2/8,6/8) including its offsets. -/
def predict (y : Table) : ℝ :=
  (-2*y 1 5 + 5*y 1 6 - 3*y 1 7 +
    3*y 2 5           + 5*y 2 7 -
      y 3 5 + 3*y 3 6 - 2*y 3 7)/8

theorem inversion (M E P : ℝ) (u v : ℝ → ℝ) :
    recoverM (panel M E P u v) = M ∧
    recoverE (panel M E P u v) = E ∧
    recoverP (panel M E P u v) = P ∧
    predict (panel M E P u v) = panel M E P u v 2 6 := by
  unfold recoverM recoverE recoverP predict panel reading
  exact ⟨by ring, by ring, by ring, by ring⟩

/-- With only two early marks the change in the middle moment can be hidden by
a row offset for every later mark. This is an ambiguity of the linear model
before imposing any restrictions on physically realizable moment triples. -/
theorem twoEarly (M E P t a₁ a₂ a b : ℝ) (u v : ℝ → ℝ)
    (row : a = a₁ ∨ a = a₂) (order : a < b) :
    reading (M + t) (E + t*((a₁ + a₂)/2)) (P + t*a₁*a₂)
      (fun x => u x - t*((a₁ + a₂)/2 - x)) v a b =
    reading M E P u v a b := by
  have h := sub_ne_zero.mpr order.ne'
  unfold reading
  field_simp
  rcases row with rfl | rfl <;> ring

/-- With only two late marks the matching column correction has opposite sign. -/
theorem twoLate (M E P t b₁ b₂ a b : ℝ) (u v : ℝ → ℝ)
    (col : b = b₁ ∨ b = b₂) (order : a < b) :
    reading (M + t) (E + t*((b₁ + b₂)/2)) (P + t*b₁*b₂)
      u (fun x => v x + t*((b₁ + b₂)/2 - x)) a b =
    reading M E P u v a b := by
  have h := sub_ne_zero.mpr order.ne'
  unfold reading
  field_simp
  rcases col with rfl | rfl <;> ring

assert_no_sorry inversion
assert_no_sorry twoEarly
assert_no_sorry twoLate

end

end ReciprocalSeam.SixMarks
