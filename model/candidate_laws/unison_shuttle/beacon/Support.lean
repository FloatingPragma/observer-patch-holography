import Mathlib.Util.AssertNoSorry

/-! Support of the two fixed-current forecasts in drive.py.

A write first reads the electric component at each edge and the loop on
each corner. The update at an edge uses its incoming registers, the gain
there, and the incoming links on its two rings. Orientation, derivatives,
electric kick and link drift can all be nonlinear. Nested propagation
through already updated links in this write is excluded by the input type.

Label zero denotes any common starting label before the first changed
input (or that input label itself). A gain at label t first enters the
registers read at t+1. In an advance comparison use the earlier source
label as t. This concerns conditional forecasts. Rerouting later gains,
a physical speed and a detectable response at the bound are separate.
-/

namespace Shuttle.Support

variable {E V S F Y Z : Type}

/-- The endpoints of a screen edge are the two corners whose loops use it. -/
structure Screen (E V : Type) where
  left : E → V
  right : E → V

def Screen.touches (g : Screen E V) (e : E) (v : V) : Prop :=
  v = g.left e ∨ v = g.right e

def Screen.near (g : Screen E V) (e j : E) : Prop :=
  ∃ v, g.touches e v ∧ g.touches j v

/-- S bundles a link and its electric register. Reading the whole incoming
pair is allowed, so projecting just the link is a special case. -/
structure Reader (g : Screen E V) (S F Y Z : Type) where
  initial : E → S
  step : Nat → (e : E) → S → F → ({j // g.near e j} → S) → S
  opening : Nat → E → S → Y
  trace : Nat → (v : V) → ({j // g.touches j v} → S) → Z

variable {g : Screen E V} (R : Reader g S F Y Z)

def run (f : Nat → E → F) : Nat → E → S
  | 0 => R.initial
  | n+1 => fun e => R.step n e (run f n e) (f n e) (fun j => run f n j.val)

def electric (f : Nat → E → F) (n : Nat) (e : E) :=
  R.opening n e (run R f n e)

def loop (f : Nat → E → F) (n : Nat) (v : V) :=
  R.trace n v (fun j => run R f n j.val)

/-- Only two properties of shortest corner distance are needed. -/
structure Radius (g : Screen E V) (source : E) where
  d : V → Nat
  origin : ∀ v, g.touches source v → d v = 0
  neighbour : ∀ e, d (g.left e) ≤ d (g.right e) + 1 ∧ d (g.right e) ≤ d (g.left e) + 1

variable {source : E} (r : Radius g source)

def Radius.edge (e : E) : Nat := min (r.d (g.left e)) (r.d (g.right e))

theorem endpoint {e : E} {v : V} (atCorner : g.touches e v) :
    r.edge e ≤ r.d v ∧ r.d v ≤ r.edge e + 1 := by
  have := r.neighbour e
  unfold Radius.edge
  rcases atCorner with rfl | rfl <;> omega

/-- Exactly the exceptional source opening and the ordinary off-edge bound. -/
def Before (t n : Nat) (e : E) : Prop :=
  n < t + 1 ∨ (e ≠ source ∧ n < t + r.edge e + 2)

theorem before_ring {t n : Nat} {v : V} {e : E}
    (early : n < t + r.d v + 1) (inc : g.touches e v) : Before r t n e := by
  by_cases h : e = source
  · subst e
    rw [r.origin v inc] at early
    exact Or.inl early
  · have := endpoint r inc
    exact Or.inr ⟨h, by omega⟩

variable {f f' : Nat → E → F} {t : Nat}
  (shared : ∀ n e, n < t ∨ e ≠ source → f n e = f' n e)

include shared in
theorem register_agreement (n : Nat) (e : E) (early : Before r t n e) :
    run R f n e = run R f' n e := by
  induction n generalizing e with
  | zero => rfl
  | succ n ih =>
    unfold Before at early
    have own : Before r t n e := by
      unfold Before
      rcases early with h | ⟨ne,h⟩
      · exact Or.inl (by omega)
      · exact Or.inr ⟨ne, by omega⟩
    have gain : n < t ∨ e ≠ source := by
      rcases early with h | ⟨ne,_⟩
      · exact Or.inl (by omega)
      · exact Or.inr ne
    simp only [run]
    rw [ih e own, shared n e gain]
    apply congrArg
    funext j
    obtain ⟨v, atE, atJ⟩ := j.property
    have : n < t + r.d v + 1 := by
      have := endpoint r atE
      rcases early with h | ⟨_,h⟩ <;> omega
    exact ih j.val (before_ring r this atJ)

include shared in
theorem opening_bound (n : Nat) (e : E)
    (changed : electric R f n e ≠ electric R f' n e) :
    t + 1 ≤ n ∧ (e ≠ source → t + r.edge e + 2 ≤ n) := by
  have late : ¬ Before r t n e := by
    intro early
    exact changed (congrArg _ (register_agreement R r shared n e early))
  exact ⟨Nat.le_of_not_gt (fun h => late (.inl h)),
    fun ne => Nat.le_of_not_gt (fun h => late (.inr ⟨ne,h⟩))⟩

include shared in
theorem loop_bound (n : Nat) (v : V)
    (changed : loop R f n v ≠ loop R f' n v) :
    t + r.d v + 1 ≤ n := by
  apply Nat.le_of_not_gt
  intro early
  apply changed
  unfold loop
  apply congrArg
  funext j
  exact register_agreement R r shared n j.val (before_ring r early j.property)

assert_no_sorry register_agreement
assert_no_sorry opening_bound
assert_no_sorry loop_bound
#print axioms register_agreement
#print axioms opening_bound
#print axioms loop_bound

end Shuttle.Support
