import Mathlib.Data.Fin.Basic

/-! Project ordinary mounted payments onto holdings, ready doors and the written
mechanical event. The common graph and side chart are parameters. Collector
arrivals can be retained by including the collector among sites never asked to
pay. An event records its paid door, sufficient to determine both local words
under the fixed receiver priorities. All grants are nonnegative. -/

namespace ClosedLeads

variable {V : Type} [DecidableEq V]

structure Bank (V : Type) where
  stock : V → Nat
  door : V → Fin 3

inductive Request (V : Type) where
  | grant (u : V) (n : Nat)
  | pay (u : V)

inductive Reading (V : Type) where
  | granted (u : V) (n : Nat)
  | refused (u : V)
  | ticket (u : V) (side : Fin 3) (v : V)

def next (j : Fin 3) : Fin 3 := ⟨(j.val + 1) % 3, Nat.mod_lt _ (by decide)⟩

def step (contact : V → Fin 3 → V) (b : Bank V) :
    Request V → Reading V × Bank V
  | .grant u n => (.granted u n, {b with stock := Function.update b.stock u (b.stock u + n)})
  | .pay u =>
    if b.stock u ≤ 1 then (.refused u, b)
    else
      let k := b.door u
      let v := contact u k
      let paid := Function.update b.stock u (b.stock u - 1)
      (.ticket u k v, ⟨Function.update paid v (paid v + 1),
                        Function.update b.door u (next k)⟩)

def Agree (mayPay : V → Prop) (a b : Bank V) : Prop :=
  a.stock = b.stock ∧ ∀ u, mayPay u → a.door u = b.door u

def Allowed (mayPay : V → Prop) : Request V → Prop
  | .grant _ _ => True
  | .pay u => mayPay u

theorem step_agrees (contact : V → Fin 3 → V) (mayPay : V → Prop) (a b : Bank V)
    (r : Request V) (ab : Agree mayPay a b) (ok : Allowed mayPay r) :
    (step contact a r).1 = (step contact b r).1 ∧
    Agree mayPay (step contact a r).2 (step contact b r).2 := by
  obtain ⟨s, d⟩ := ab
  cases r with
  | grant u n => exact ⟨rfl, by simpa [step, Agree, s] using d⟩
  | pay u =>
    have k : a.door u = b.door u := d u ok
    by_cases h : b.stock u ≤ 1
    · simpa [step, s, h, Agree] using d
    · simp only [step, s, h, if_false, k, Agree, true_and]
      constructor
      · rw [k]
      intro v hv
      by_cases vu : v = u
      · subst v
        rw [Function.update_self, Function.update_self]
      · simpa [Function.update_of_ne vu] using d v hv

/-- A policy can use its entire reversed fresh event history. Coupling its fair
randomness to the same tape makes each fixed tape one such policy. -/
def run (contact : V → Fin 3 → V) (choose : List (Reading V) → Request V) :
    Nat → Bank V → List (Reading V) → List (Reading V)
  | 0, _, hist => hist
  | n+1, b, hist =>
    let (r, b') := step contact b (choose hist)
    run contact choose n b' (r :: hist)

theorem all_finite_policies (contact : V → Fin 3 → V) (mayPay : V → Prop)
    (choose : List (Reading V) → Request V) (ok : ∀ hist, Allowed mayPay (choose hist))
    (n : Nat) (a b : Bank V) (ab : Agree mayPay a b) (hist : List (Reading V)) :
    run contact choose n a hist = run contact choose n b hist := by
  induction n generalizing a b hist with
  | zero => rfl
  | succ n ih =>
    obtain ⟨read, states⟩ := step_agrees contact mayPay a b (choose hist) ab (ok hist)
    simp only [run]
    rw [read]
    exact ih _ _ states _

end ClosedLeads
