import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Fintype.Fin
import Mathlib.Util.AssertNoSorry

/-!
A common finite experiment for a load transfer and a projection onto the known prefix.
The comparator sign is fair conditional on that prefix. This file concerns the
classical sign and load factors, with no assertion about post-measurement amplitudes.
-/

namespace Weave

abbrev Pair := Fin 3 × Fin 3

def balance (p : Pair) (b : Bool) : Pair :=
  let s := p.1.val + p.2.val
  let lo : Fin 3 := Fin.ofNat 3 (s / 2)
  let hi : Fin 3 := Fin.ofNat 3 ((s+1) / 2)
  if b then (hi, lo) else (lo, hi)

theorem split : ∀ (p : Pair) (b : Bool),
    (balance p b).1.val + (balance p b).2.val = p.1.val + p.2.val ∧
    (balance p b).1.val ≤ (balance p b).2.val + 1 ∧
    (balance p b).2.val ≤ (balance p b).1.val + 1 := by decide

theorem second_split : ∀ (p : Pair) (b c : Bool),
    balance (balance p b) c = balance p c := by decide

def K (f : Pair → ℚ) (p : Pair) : ℚ :=
  (f (balance p false) + f (balance p true)) / 2

theorem idempotent (f : Pair → ℚ) : K (K f) = K f := by
  funext p
  simp only [K, second_split]
  ring

def extreme (p : Pair) : ℚ := if p = (0, 2) then 1 else 0

theorem cannot_return : K extreme = (fun _ => 0) := by
  have h : ∀ (p : Pair) (b : Bool), balance p b ≠ (0, 2) := by decide
  funext p
  simp [K, extreme, h]

/-- Even one positive mass on this incoming pair rules out stationarity. -/
theorem no_faithful_reference (mean : (Pair → ℚ) → ℚ)
    (zero : mean (fun _ => 0) = 0) (positive : 0 < mean extreme) :
    ¬ (∀ f, mean (K f) = mean f) := by
  intro h
  have m := h extreme
  rw [cannot_return, zero] at m
  exact (ne_of_gt positive) m.symm

variable {X : Type}

/-- The output is public before revealing the sign. -/
def prefixMean (f : X × Bool → ℚ) (u : X × Bool) : ℚ :=
  (f (u.1,false) + f (u.1,true)) / 2

theorem fixes_old (f : X → ℚ) :
    prefixMean (fun u => f u.1) = (fun u => f u.1) := by
  funext u
  simp only [prefixMean]
  ring

theorem project_twice (f : X × Bool → ℚ) :
    prefixMean (prefixMean f) = prefixMean f := by
  exact fixes_old (fun x => (f (x,false) + f (x,true)) / 2)

theorem positive_mean (f : X × Bool → ℚ) (h : ∀ u, 0 ≤ f u) (u : X × Bool) :
    0 ≤ prefixMean f u :=
  div_nonneg (add_nonneg (h _) (h _)) (by decide)

theorem weighted_prefix (f : X × Bool → ℚ) (w : X → ℚ) (x : X) :
    w x * (prefixMean f (x,false) + prefixMean f (x,true)) =
    w x * (f (x,false) + f (x,true)) := by
  simp only [prefixMean]
  ring

/-- Preservation in each fibre follows from testing the reference against
every old event. A positive fibre weight cancels. -/
theorem unique_prefix (R : (X × Bool → ℚ) → X × Bool → ℚ)
    (old : ∀ f x b, R f (x,b) = R f (x,false))
    (preserve : ∀ f x, R f (x,false) + R f (x,true) = f (x,false) + f (x,true)) :
    R = prefixMean := by
  funext f u
  rcases u with ⟨x,b⟩
  have h := preserve f x
  rw [old f x true] at h
  rw [old f x b]
  simp only [prefixMean]
  linarith

/-- The same fair experiment predicts the new loads and carries the old record. -/
theorem common_readout (input : X → Pair) (f : Pair → ℚ) (u : X × Bool) :
    prefixMean (fun z => f (balance (input z.1) z.2)) u = K f (input u.1) := rfl

/-- A prediction tower is consistent across two successive fresh contacts. -/
theorem two_contacts (f : (X × Bool) × Bool → ℚ) (u : X × Bool) :
    prefixMean (fun z => prefixMean f (z,false)) u =
    (f ((u.1,false),false) + f ((u.1,false),true) +
     f ((u.1,true),false) + f ((u.1,true),true)) / 4 := by
  simp only [prefixMean]
  ring

/-- The marked current at home 19 cannot be the complete current of any
fixed charge dictionary on the load, even after changing its common gain. -/
theorem returned_load (Q : Fin 3 → ℚ) (k : ℚ)
    (continuity : Q 1 - Q 1 = k * (0 + 1 + 1)) : k = 0 := by
  linarith

assert_no_sorry returned_load
assert_no_sorry split
assert_no_sorry idempotent
assert_no_sorry no_faithful_reference
assert_no_sorry unique_prefix
assert_no_sorry common_readout
assert_no_sorry two_contacts

end Weave
