import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

open Finset

namespace ReciprocalSeam.RouteOrder

section Tree

variable {V E : Type} [Fintype E] [DecidableEq E]
variable (M : V → E → ℝ) (side : E → Finset V)

/-- For each edge a signed cut reads that edge alone. For an oriented
tree take the component containing the positive end after edge deletion. -/
def SingleCuts : Prop := ∀ e f, ∑ v ∈ side e, M v f = if f = e then 1 else 0

def outward (j : E → ℝ) (v : V) := ∑ f, M v f * j f

theorem read_edge (h : SingleCuts M side) (j : E → ℝ) (e : E) :
    ∑ v ∈ side e, outward M j v = j e := by
  unfold outward
  rw [sum_comm]
  simp_rw [← sum_mul, h e]
  simp

/-- Difference of the two proposed charge densities at each owner,
relative to their common sharp preparation. -/
def shift (r base : V → ℝ) (e : E) := ∑ v ∈ side e, (r v - base v)

omit [Fintype E] [DecidableEq E] in
theorem opening (base : V → ℝ) (e : E) : shift side base base e = 0 := by
  simp [shift]

/-- For every material transition x→y the change of dressing exactly
intertwines both link updates. x,y denote the local assignment differences.
This is a statement per term, with arbitrary incoming electric record F. -/
theorem intertwine (h : SingleCuts M side) (x y base : V → ℝ) (j k F : E → ℝ)
    (balance : ∀ v, outward M k v - outward M j v = y v - x v) (e : E) :
    F e + shift side x base e + k e = F e + j e + shift side y base e := by
  have change : k e - j e = shift side y base e - shift side x base e := by
    rw [← read_edge M side h k e, ← read_edge M side h j e]
    unfold shift
    rw [← sum_sub_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun v _ => by rw [balance]; ring
  linarith

end Tree

/-- A bare turn mixing weak labels is compatible with a reassignment
exactly when the weak gap is unchanged. -/
theorem bare_flip (u l u' l' : ℝ) :
    u' - u = l' - l ↔ u' - l' = u - l := by
  constructor <;> intro <;> linarith

/-- Bright probability conditional on a product, with sharp nonperiodic
records and matched phases. Orthogonal displaced records have no cross term. -/
noncomputable def bright (q : ℝ) : ℝ := if q = 0 then 1 else 1/2

theorem pooled (u l d : ℝ) (conserve : d = u + l) :
    (bright u + bright l)/2 = 3/4 ↔
      d ≠ 0 ∧ ((u = 0 ∧ l = d) ∨ (l = 0 ∧ u = d)) := by
  subst d
  by_cases a : u = 0 <;> by_cases b : l = 0 <;> simp [bright, a, b] <;> norm_num

theorem shift_selector (t : ℝ) :
    (bright t + bright (t-1))/2 = 3/4 ↔ t = 0 ∨ t = 1 := by
  rw [pooled t (t-1) (t+(t-1)) rfl]
  constructor
  · rintro ⟨_, ⟨a, _⟩ | ⟨b, _⟩⟩
    · exact Or.inl a
    · exact Or.inr (by linarith)
  · rintro (rfl|rfl) <;> norm_num

end ReciprocalSeam.RouteOrder

#print axioms ReciprocalSeam.RouteOrder.intertwine
#print axioms ReciprocalSeam.RouteOrder.pooled
#print axioms ReciprocalSeam.RouteOrder.shift_selector
