import Mathlib.Algebra.Group.Action.Defs
import Mathlib.Algebra.Ring.Equiv

/-!
# Future books from operational data, and readings that settled data cannot select

**What is read.** A controller holds a book of readings. At each contact it chooses the next
question from its whole book and from an external control, and the contact returns one more
reading (`readFuture`).

**What is assumed.** For `future_readout`: the next contact and its reading factor through a
projection `project` of the state, the operational data (`factors`). For
`endpoint_cannot_select`: two histories share one settled configuration and differ in one
reading. For `state_only_fixed`: a selector is covariant under an action. For
`commutes_after_iff`: a ring automorphism fixes a reference element.

**What follows.** Two states with equal operational data give the same book after every finite
list of controls, for every controller that starts from the same book (`future_readout`). No
function of the settled configuration returns the differing reading (`endpoint_cannot_select`).
A covariant selector maps a state fixed by a symmetry to a selection fixed by that symmetry
(`state_only_fixed`). A reversible clock action that fixes the reference preserves and reflects
commutation with it (`commutes_after_iff`).
-/

set_option autoImplicit false

namespace OPH.FutureBooks

/-- The book after a finite list of controls: at each contact the controller chooses an action
from its whole book and one control, and the reading of the contact is added to the book. -/
def readFuture {State Action Reading Control : Type*}
    (choose : List Reading → Control → Action)
    (step : State → Action → State × Reading) (state : State)
    (book : List Reading) : List Control → List Reading
  | [] => book
  | x :: xs =>
    let next := step state (choose book x)
    readFuture choose step next.1 (next.2 :: book) xs

/-- If the next state's data and the reading of every contact are functions of the data
`project s` and the action, two states with equal data give equal books after every finite list
of controls, from one starting book. -/
theorem future_readout {State Data Action Reading Control : Type*}
    (project : State → Data) (choose : List Reading → Control → Action)
    (step : State → Action → State × Reading) (update : Data → Action → Data × Reading)
    (factors : ∀ s a, (project (step s a).1, (step s a).2) = update (project s) a)
    (left right : State) (same : project left = project right)
    (book : List Reading) (controls : List Control) :
    readFuture choose step left book controls = readFuture choose step right book controls := by
  induction controls generalizing left right book with
  | nil => rfl
  | cons x xs ih =>
    let a := choose book x
    have h : (project (step left a).1, (step left a).2) =
        (project (step right a).1, (step right a).2) := by
      rw [factors, factors, same]
    have h₁ := congrArg Prod.fst h
    have h₂ := congrArg Prod.snd h
    dsimp at h₁ h₂
    simp only [readFuture]
    change readFuture choose step (step left a).1 ((step left a).2 :: book) xs =
      readFuture choose step (step right a).1 ((step right a).2 :: book) xs
    rw [h₂]
    exact ih _ _ h₁ _

/-- If two histories share the settled configuration and differ in a reading, no function of
the settled configuration returns that reading on every history. -/
theorem endpoint_cannot_select {H S E : Type*} (settled : H → S) (read : H → E)
    {a b : H} (same : settled a = settled b) (different : read a ≠ read b) :
    ¬ ∃ f : S → E, ∀ h, f (settled h) = read h := by
  rintro ⟨f, hf⟩
  exact different ((hf a).symm.trans ((congrArg f same).trans (hf b)))

/-- A covariant selector sends a state fixed by `g` to a selection fixed by `g`. -/
theorem state_only_fixed {G S E : Type*} [SMul G S] [SMul G E]
    (select : S → E) (covariant : ∀ (g : G) (s : S), select (g • s) = g • select s)
    (g : G) (s : S) (fixed : g • s = s) : g • select s = select s := by
  rw [← covariant, fixed]

/-- For a ring automorphism `g` that fixes `rho`, the element `g e` commutes with `rho` exactly
when `e` commutes with `rho`. -/
theorem commutes_after_iff {A : Type*} [Semiring A] (g : A ≃+* A) (rho e : A)
    (hr : g rho = rho) : rho * g e = g e * rho ↔ rho * e = e * rho := by
  have h : g (rho * e) = g (e * rho) ↔ rho * e = e * rho := g.injective.eq_iff
  simpa [map_mul, hr] using h

#print axioms future_readout
#print axioms endpoint_cannot_select
#print axioms state_only_fixed
#print axioms commutes_after_iff

end OPH.FutureBooks
