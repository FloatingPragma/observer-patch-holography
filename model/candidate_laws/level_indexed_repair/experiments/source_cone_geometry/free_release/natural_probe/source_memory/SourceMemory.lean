import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.SourceMemory

/-- The last home of the directed walk may be the collector. -/
inductive Passage {V : Type} (door : V → Fin 3 → V)
    (permitted : V → Fin 3 → Prop) : V → V → Prop
  | stop (u : V) : Passage door permitted u u
  | step {u last : V} (d : Fin 3) (permittedStep : permitted u d)
      (rest : Passage door permitted (door u d) last) : Passage door permitted u last

/-- Each complete turn has paid all three doors. For a recipient with unchanged
storage each individual inbound count is at most its aggregate outgoing work.
A positive local grant strengthens that inequality. Its extension to a
collector with zero jobs says this formation lost no payment there. -/
theorem positive_along_passage {V : Type} (door : V → Fin 3 → V)
    (jobs : V → Nat) (traffic : V → Fin 3 → Nat) (deposit : V)
    (turns : ∀ u d, jobs u / 3 ≤ traffic u d)
    (balance : ∀ u d, door u d ≠ deposit → traffic u d ≤ jobs (door u d))
    {u v : V}
    (path : Passage door (fun h d => jobs h % 3 = 0 ∧ door h d ≠ deposit) u v) :
    0 < jobs u → 0 < jobs v := by
  induction path with
  | stop a => exact id
  | @step a last d clean rest ih =>
    intro worked
    obtain ⟨restored, off⟩ := clean
    have positive : 0 < jobs a / 3 := by omega
    exact ih (lt_of_lt_of_le positive (le_trans (turns a d) (balance a d off)))

/-- A source payer and a zero-loss collector cannot be connected by a path
of restored directions avoiding the deposit. -/
theorem separating_directions {V : Type} (door : V → Fin 3 → V)
    (jobs : V → Nat) (traffic : V → Fin 3 → Nat) (deposit start collector : V)
    (turns : ∀ u d, jobs u / 3 ≤ traffic u d)
    (balance : ∀ u d, door u d ≠ deposit → traffic u d ≤ jobs (door u d))
    (startPaid : 0 < jobs start) (noWork : jobs collector = 0) :
    ¬ Passage door (fun h d => jobs h % 3 = 0 ∧ door h d ≠ deposit) start collector := by
  intro path
  have finish := positive_along_passage door jobs traffic deposit turns balance path startPaid
  omega

/-- The same number of common preceding probe payments preserves the phase
difference at the first payer with a remembered source turn. -/
theorem first_door (opening sourcePayments priorProbe : Nat) :
    (opening + sourcePayments + priorProbe) % 3 = (opening + priorProbe) % 3 ↔
      sourcePayments % 3 = 0 := by omega

assert_no_sorry positive_along_passage
assert_no_sorry separating_directions
assert_no_sorry first_door

end OPH.SourceMemory
