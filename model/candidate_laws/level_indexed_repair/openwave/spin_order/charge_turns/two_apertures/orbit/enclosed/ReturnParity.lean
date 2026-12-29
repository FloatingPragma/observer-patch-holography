import Mathlib

namespace ReturnParity

/-- A geometric edge contributes one to a contour when exactly one of its
endpoints is in the chosen set. Work in parity units throughout. -/
def mark (inside : Bool) : ZMod 2 := if inside then 1 else 0

theorem crossedEdge (a b : Bool) :
    mark (xor a b) = mark a + mark b := by
  cases a <;> cases b <;> decide

variable {V E : Type*} [Fintype V] [Fintype E] [DecidableEq V]

/-- Endpoint incidence at a given corner, reduced modulo two. -/
def incidence (a b v : V) : ZMod 2 :=
  (if a = v then 1 else 0) + (if b = v then 1 else 0)

theorem contour (inside : V → Bool) (left right : E → V) :
    (∑ e, mark (xor (inside (left e)) (inside (right e)))) =
      ∑ v, mark (inside v) * ∑ e, incidence (left e) (right e) v := by
  classical
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro e _
  rw [crossedEdge]
  simp [incidence, mul_add, Finset.sum_add_distrib]

/-- A roster identifying the odd-degree corners suffices to predict the
parity of any contour obtained by separating a chosen set of corners. -/
theorem enclosed (inside special : V → Bool) (left right : E → V)
    (roster : ∀ v, (∑ e, incidence (left e) (right e) v) = mark (special v)) :
    (∑ e, mark (xor (inside (left e)) (inside (right e)))) =
      ∑ v, mark (inside v) * mark (special v) := by
  rw [contour]
  simp_rw [roster]

end ReturnParity
