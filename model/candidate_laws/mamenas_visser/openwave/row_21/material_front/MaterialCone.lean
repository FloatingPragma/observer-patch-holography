import Mathlib

namespace OPH.MamenasVisser.MaterialCone

/-- A deterministic realization of one local instrument, including its
local randomness and record. Both endpoints can be written together. -/
structure Contact (P S : Type*) where
  left : P
  right : P
  service : S → S → S × S

variable {P S : Type*} [DecidableEq P]

def step (e : Contact P S) (x : P → S) (p : P) : S :=
  if p = e.left then (e.service (x e.left) (x e.right)).1
  else if p = e.right then (e.service (x e.left) (x e.right)).2 else x p

def grow (e : Contact P S) (R : Set P) : Set P :=
  {p | p ∈ R ∨
    ((p = e.left ∨ p = e.right) ∧ (e.left ∈ R ∨ e.right ∈ R))}

theorem step_outside (e : Contact P S) (R : Set P) (x y : P → S)
    (before : ∀ p, p ∉ R → x p = y p) :
    ∀ p, p ∉ grow e R → step e x p = step e y p := by
  intro p hp
  have h0 : p ∉ R := fun h => hp (Or.inl h)
  by_cases touched : p = e.left ∨ p = e.right
  · have hl : e.left ∉ R := fun h => hp (Or.inr ⟨touched, Or.inl h⟩)
    have hr : e.right ∉ R := fun h => hp (Or.inr ⟨touched, Or.inr h⟩)
    simp only [step, before e.left hl, before e.right hr, before p h0]
  · have hl : p ≠ e.left := fun h => touched (Or.inl h)
    have hr : p ≠ e.right := fun h => touched (Or.inr h)
    simp [step, hl, hr, before p h0]

/-- Exogenous local histories start equal outside R. No later selection
on a remote outcome enters either input to the same service. -/
theorem word_outside (es : List (Contact P S)) (R : Set P) (x y : P → S)
    (before : ∀ p, p ∉ R → x p = y p) :
    ∀ p, p ∉ es.foldl (fun Z e => grow e Z) R →
      es.foldl (fun z e => step e z) x p = es.foldl (fun z e => step e z) y p := by
  induction es generalizing R x y with
  | nil => exact before
  | cons e rest ih => exact ih (grow e R) (step e x) (step e y) (step_outside e R x y before)

omit [DecidableEq P] in
/-- A contact can extend an influence path by at most one graph edge. -/
theorem radius_step (e : Contact P S) (R : Set P) (distance : P → ℕ) (n : ℕ)
    (hR : ∀ p ∈ R, distance p ≤ n)
    (lr : distance e.left ≤ distance e.right + 1)
    (rl : distance e.right ≤ distance e.left + 1) :
    ∀ p ∈ grow e R, distance p ≤ n+1 := by
  intro p hp
  rcases hp with inside | ⟨side, cause⟩
  · exact Nat.le_trans (hR p inside) (Nat.le_succ n)
  · rcases side with rfl | rfl <;> rcases cause with h | h
    · have := hR _ h; omega
    · have := hR _ h; omega
    · have := hR _ h; omega
    · have := hR _ h; omega

end OPH.MamenasVisser.MaterialCone
