import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.CharP.Two
import Mathlib.Data.ZMod.Basic

/-! An added bond-register experiment on a finite graph. A closed cut reads
occupied crossing bonds modulo two. A station reads its incident bonds modulo
two. The archive supplies the graph; the experiment supplies the bond updates. -/

namespace ScreenBondExperiment

variable {V E : Type*} [DecidableEq V]

def star (edges : Finset E) (left right : E → V) (mark : E → ZMod 2) (v : V) : ZMod 2 :=
  ∑ e ∈ edges, ((if v = left e then mark e else 0) + (if v = right e then mark e else 0))

def cut (edges : Finset E) (left right : E → V) (mark : E → ZMod 2) (inside : Finset V) :
    ZMod 2 :=
  ∑ e ∈ edges, if (left e ∈ inside ↔ right e ∈ inside) then 0 else mark e

theorem enclosing_reading (edges : Finset E) (left right : E → V) (mark : E → ZMod 2)
    (inside : Finset V) :
    ∑ v ∈ inside, star edges left right mark v = cut edges left right mark inside := by
  unfold star cut
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro e _
  rw [Finset.sum_add_distrib]
  by_cases a : left e ∈ inside <;> by_cases b : right e ∈ inside <;>
    simp [a, b, CharTwo.add_self_eq_zero]

def indicator (v w : V) : ZMod 2 := if v = w then 1 else 0

/-- Each toggle adds one incident bit at each endpoint of the traversed bond. -/
def walkStar (v : V) : V → List V → ZMod 2
  | _, [] => 0
  | a, b :: rest => (indicator v a + indicator v b) + walkStar v b rest

def endpoint : V → List V → V
  | a, [] => a
  | _, b :: rest => endpoint b rest

theorem only_endpoints (v start : V) (route : List V) :
    walkStar v start route = indicator v start + indicator v (endpoint start route) := by
  induction route generalizing start with
  | nil => simp [walkStar, endpoint, CharTwo.add_self_eq_zero]
  | cons next rest ih =>
    rw [walkStar, ih]
    simp [endpoint, add_assoc, CharTwo.add_cancel_left]

theorem closed_walk_fuses (v start : V) (route : List V) (closed : endpoint start route = start) :
    walkStar v start route = 0 := by
  rw [only_endpoints, closed, CharTwo.add_self_eq_zero]

end ScreenBondExperiment
