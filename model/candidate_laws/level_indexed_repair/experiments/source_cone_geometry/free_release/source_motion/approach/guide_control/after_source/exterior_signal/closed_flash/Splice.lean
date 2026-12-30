import Mathlib.Data.List.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace ClosedFlash

variable {V : Type} [DecidableEq V]
abbrev Hand (V : Type) := V → Nat
def tick (h : Hand V) (atSite : V) : Hand V :=
  fun u => h u + if u = atSite then 1 else 0
def rotate (h : Hand V) (sites : List V) : Hand V :=
  fun u => h u + if u ∈ sites then 1 else 0

/-- Payees of a single freely forwarded surplus, starting on an occupied home.
The list contains each paying home; the last receiver is stated separately. -/
inductive Flight (door : V → Nat → V) : Hand V → V → List V → Hand V → V → Prop
  | rest (h x) : Flight door h x [] h x
  | pay {h x xs k y} (later : Flight door (tick h x) (door x (h x)) xs k y) :
      Flight door h x (x::xs) k y

theorem join {door : V → Nat → V} {h k m : Hand V} {x y z : V} {a b : List V}
    (first : Flight door h x a k y) (second : Flight door k y b m z) :
    Flight door h x (a++b) m z := by
  induction first with
  | rest => simpa using second
  | pay _ ih => exact .pay (ih second)

def follows (toSite : V → V) (xs : List V) (stop : V) : Prop :=
  match xs with
  | [] => True
  | x::tail => toSite x = tail.headD stop ∧ follows toSite tail stop

/-- In a simple directed cycle cut at x, on one surplus the first pass uses
exactly the registered doors, returns to x, and advances each payer once. -/
theorem traversal (door : V → Nat → V) (toSite : V → V) (xs : List V) (stop : V)
    (h : Hand V) (distinct : xs.Nodup) (chain : follows toSite xs stop)
    (ready : ∀ u ∈ xs, door u (h u) = toSite u) :
    Flight door h (xs.headD stop) xs (rotate h xs) stop := by
  induction xs generalizing h with
  | nil =>
    have eq : rotate h [] = h := by funext u; simp [rotate]
    rw [eq]; exact .rest _ _
  | cons x xs ih =>
    obtain ⟨fresh, rest⟩ := List.nodup_cons.mp distinct
    obtain ⟨edge, connected⟩ := chain
    have same : rotate (tick h x) xs = rotate h (x::xs) := by
      funext u
      by_cases ux : u = x
      · subst u; simp [tick, rotate, fresh]
      · simp [tick, rotate, ux]
    rw [← same]
    apply Flight.pay
    change Flight door (tick h x) (door x (h x)) xs (rotate (tick h x) xs) stop
    rw [ready x (by simp), edge]
    apply ih _ rest connected
    intro u hu
    have ux : u ≠ x := by intro e; subst u; exact fresh hu
    simpa [tick, ux] using ready u (List.mem_cons_of_mem x hu)

theorem avoid {door : V → Nat → V} {h k : Hand V} {x y : V} {pre : List V}
    (path : Flight door h x pre k y) (cycle : List V)
    (apart : ∀ p ∈ pre, p ∉ cycle) :
    Flight door (rotate h cycle) x pre (rotate k cycle) y ∧
    (∀ u ∈ cycle, k u = h u) := by
  induction path with
  | rest => exact ⟨.rest _ _, fun _ _ => rfl⟩
  | @pay h x xs k y _ ih =>
    have hx := apart x (by simp)
    have tail := ih (fun u hu => apart u (List.mem_cons_of_mem x hu))
    have commute : tick (rotate h cycle) x = rotate (tick h x) cycle := by
      funext v
      simp only [tick,rotate]
      omega
    constructor
    · apply Flight.pay
      rw [commute]
      simpa [rotate, hx] using tail.1
    · intro u hu
      have ux : u ≠ x := by intro e; subst u; exact hx hu
      simpa [tick,ux] using tail.2 u hu

/-- Exact equality of the remaining direction traces after one insertion.
For a passive exterior detector the extra issues never reach it. -/
theorem firstHit {door : V → Nat → V} {h k m : Hand V} {x entry stop : V}
    {pre cycle tail : List V} (before : Flight door h x pre k entry)
    (apart : ∀ p ∈ pre, p ∉ cycle) (distinct : cycle.Nodup)
    (first : cycle.headD entry = entry) (chain : follows (fun u => door u (h u)) cycle entry)
    (afterward : Flight door (rotate k cycle) entry tail m stop) :
    Flight door h x (pre ++ cycle ++ tail) m stop ∧
    Flight door (rotate h cycle) x (pre ++ tail) m stop := by
  obtain ⟨passed, fixed⟩ := avoid before cycle apart
  have turn := traversal door _ cycle entry k distinct chain
    (fun u hu => by rw [fixed u hu])
  rw [first] at turn
  exact ⟨join (join before turn) afterward, join passed afterward⟩

assert_no_sorry traversal
assert_no_sorry avoid
assert_no_sorry firstHit

end ClosedFlash
