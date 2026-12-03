import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

namespace ReciprocalSeam.MaterialRoutes

abbrev Load := Fin 3
abbrev Pair := Load × Load

def strict (p : Pair) : Bool :=
  (p == (0, 2)) || (p == (2, 0))

def repair (p : Pair) : Pair := if strict p then (1, 1) else p

abbrev near (a b : Load) : Prop := a.val ≤ b.val + 1 ∧ b.val ≤ a.val + 1

/-- When both contacts issue the same flag, each differing load persists
unchanged and equal loads stay equal. Two opposite strict orientations are
excluded by the one-unit bound. -/
theorem local_mark : ∀ (a b c d : Load),
    near a c → near b d → strict (a,b) = strict (c,d) →
    let p := repair (a,b)
    let q := repair (c,d)
    (near p.1 q.1 ∧ (p.1 = q.1 ↔ a = c)) ∧
    (near p.2 q.2 ∧ (p.2 = q.2 ↔ b = d)) := by
  decide

variable {Site : Type*} [DecidableEq Site]

def step (s : Site → Load) (edge : Site × Site) (i : Site) : Load :=
  let p := repair (s edge.1, s edge.2)
  if i = edge.1 then p.1 else if i = edge.2 then p.2 else s i

def guards (s : Site → Load) : List (Site × Site) → List Bool
  | [] => []
  | e :: es => strict (s e.1, s e.2) :: guards (step s e) es

/-- A common guard history preserves exactly the set of sites where the
two preparations differed, throughout any finite shared contact list. -/
theorem common_guards (s t : Site → Load) (es : List (Site × Site))
    (bound : ∀ i, near (s i) (t i)) (same : guards s es = guards t es) :
    ∀ i, (es.foldl step s) i = (es.foldl step t) i ↔ s i = t i := by
  induction es generalizing s t with
  | nil => simp
  | cons e es ih =>
    obtain ⟨flag, tail⟩ := List.cons.inj same
    have h := local_mark _ _ _ _ (bound e.1) (bound e.2) flag
    have each (i : Site) : near (step s e i) (step t e i) ∧
        (step s e i = step t e i ↔ s i = t i) := by
      by_cases left : i = e.1
      · simpa [step, left] using h.1
      · by_cases right : i = e.2
        · subst i
          simpa [step, left] using h.2
        · simpa [step, left, right] using bound i
    intro i
    exact (ih _ _ (fun j => (each j).1) tail i).trans (each i).2

/-- Summing over accessible classical record labels removes the interference
term when the two arms have disjoint support in those labels. -/
theorem disjoint_cross_term {Label : Type*} (labels : Finset Label)
    (a b : Label → ℂ) (phase : ℂ)
    (disjoint : ∀ i ∈ labels, a i = 0 ∨ b i = 0) :
    ∑ i ∈ labels, (phase * a i * star (b i)) = 0 := by
  apply Finset.sum_eq_zero
  intro i hi
  rcases disjoint i hi with left | right
  · simp [left]
  · simp [right]

end ReciprocalSeam.MaterialRoutes
