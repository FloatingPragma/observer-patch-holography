import ObserverPatchHolography.PayRule.Priority
import Mathlib.Tactic.DeriveFintype
import Mathlib.Util.AssertNoSorry

/-!
# The repair law: another priority can change which register writes a page first

WHAT IS READ.  The service of the lane rule (`ObserverPatchHolography.PayRule.Lanes`,
`ObserverPatchHolography.PayRule.Service`) with the rule of records of the law
(`ObserverPatchHolography.PayRule.Labels.rule`): labels by union, a seal when the labels of a
register first form a pair, one page per pair, each page naming its pair, its writer and its stamp.

WHAT IS ASSUMED.  Nothing beyond these definitions.  The example fixes one network, one opening,
one schedule and two priority lists.

THE EXAMPLE.  Five registers: the sources `s0, s1, s2` with one source label each (`0`, `1`, `2`)
and three units, and the receivers `ra, rb` with no label and one unit.  Side `0` of every source
leads to `ra`, side `1` to `rb`, side `2` to a collector; every side of `ra` and `rb` leads to a
collector.  The sources form the lane that issues first.  Under the priority `prioA` the receiver
`ra` takes the units of `s0, s1, s2` in this order and `rb` those of `s0, s2, s1`; the priority
`prioB` exchanges the two orders.  No grants are made.  The readers of the rule are `s0` and `s1`;
no link joins them, so no offer and no confirmation travels.

WHAT IS PROVED (remark `rem:limits` (b) of the executable paper, last sentence, "It can change
which register writes a page first").
* `laneRule_A`, `laneRule_B`, `sched_lane`: both services satisfy the lane rule with a schedule of
  the lane rule.
* `settled_A`, `settled_B`, `same_counts`: after two half-services both services have settled (no
  register holds more than one unit), and by `Network.priority_keeps_counts` they end with the same
  stocks, hands, payment counts through every side and units collected.
* `pages_A`, `pages_B`: after the first half-service, under `prioA` the receiver `ra` holds the page
  of the pair `{0, 1}` with writer `ra` and stamp `2`, and `rb` holds the page of `{0, 2}` with
  writer `rb`; under `prioB` the writers are exchanged.
* `priority_changes_writer`: once both services have settled with the same counts, the only page
  of the pair `{0, 1}` in the bank was written by `ra` under one priority and by `rb` under the
  other.

A half-service is a work index.  It is no time of any observer.
-/

namespace OPH.PayRule

namespace PriorityPages

open Labels

/-- The five registers of the example: the sources `s0, s1, s2` and the receivers `ra, rb`. -/
inductive Five
  | s0
  | s1
  | s2
  | ra
  | rb
  deriving DecidableEq, Fintype

/-- The network: side `0` of every source leads to `ra`, side `1` to `rb`, side `2` to a collector;
every side of a receiver leads to a collector. -/
def net : Network Five where
  near h k := match h with
    | .s0 | .s1 | .s2 => if k = 0 then some .ra else if k = 1 then some .rb else none
    | .ra | .rb => none

/-- The lanes: the receivers form one lane, the sources the other. -/
def lane : Five → Bool
  | .ra | .rb => true
  | _ => false

/-- The first priority: `ra` takes the units of `s0, s1, s2` in this order, `rb` those of
`s0, s2, s1`. -/
def prioA : Five → List (Five × Fin 3)
  | .ra => [(.s0, 0), (.s1, 0), (.s2, 0)]
  | .rb => [(.s0, 1), (.s2, 1), (.s1, 1)]
  | _ => []

/-- The second priority: the two orders of `prioA` exchanged. -/
def prioB : Five → List (Five × Fin 3)
  | .ra => [(.s0, 0), (.s2, 0), (.s1, 0)]
  | .rb => [(.s0, 1), (.s1, 1), (.s2, 1)]
  | _ => []

/-- The schedule: in even half-services the sources issue and the receivers receive, in odd ones
the other way round. -/
def sched (n : ℕ) (_ : Bank Five (Book Five ℕ) (Payload Five ℕ)) : List Five × List Five :=
  if n % 2 = 0 then ([.s0, .s1, .s2], [.ra, .rb]) else ([.ra, .rb], [.s0, .s1, .s2])

/-- The source label of every register: `0, 1, 2` for the sources, none for the receivers. -/
def label : Five → Finset ℕ
  | .s0 => {0}
  | .s1 => {1}
  | .s2 => {2}
  | _ => ∅

/-- The opening: three units at every source, one at every receiver, every hand at side `0`, the
source labels, no page, and no unit in flight. -/
def start : Bank Five (Book Five ℕ) (Payload Five ℕ) where
  regs w :=
    { stock := if w = .ra ∨ w = .rb then 1 else 3
      hand := 0
      sent := fun _ => 0
      credits := 0
      book := ⟨label w, [], 0, 0, [], []⟩
      journal := [] }
  mail _ _ := none
  collected := 0

/-- The rule of records of the law on this network, with the readers `s0` and `s1`. -/
def rules : Records Five (Book Five ℕ) (Payload Five ℕ) := rule net .s0 .s1

/-- The preparation that grants nothing. -/
def noGrant : ℕ → Bank Five (Book Five ℕ) (Payload Five ℕ) → Five → ℕ := fun _ _ _ => 0

/-- The bank after `n` half-services under the priority `prio`. -/
def hist (prio : Five → List (Five × Fin 3)) (n : ℕ) : Bank Five (Book Five ℕ) (Payload Five ℕ) :=
  net.history rules prio (grantPrep noGrant) sched start n

/-- The pages of register `x` of a bank, each read as its pair, its writer and its stamp. -/
def pagesOf (b : Bank Five (Book Five ℕ) (Payload Five ℕ)) (x : Five) :
    List (Finset ℕ × Five × ℕ) :=
  (b.regs x).book.pages.map (fun pg => (pg.pair, pg.writer, pg.stamp))

/-- The writers of all pages of the pair `s` held anywhere in a bank, register by register. -/
def writers (b : Bank Five (Book Five ℕ) (Payload Five ℕ)) (s : Finset ℕ) : List Five :=
  ([Five.s0, .s1, .s2, .ra, .rb].flatMap (fun x => (b.regs x).book.pages)).filterMap
    (fun pg => if pg.pair = s then some pg.writer else none)

/-- The first priority satisfies the lane rule: links join the two lanes, and the list of every
receiver names every gateway into it once. -/
theorem laneRule_A : net.LaneRule prioA lane := ⟨by decide, by decide, by decide⟩

/-- The second priority satisfies the lane rule. -/
theorem laneRule_B : net.LaneRule prioB lane := ⟨by decide, by decide, by decide⟩

/-- The schedule is a schedule of the lane rule with the sources issuing first. -/
theorem sched_lane : LaneSchedule lane false sched := by
  intro n b
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · have e : sched n b = ([.s0, .s1, .s2], [.ra, .rb]) := by simp [sched, h]
    have l : laneAt false n = false := by simp [laneAt, h]
    rw [e, l]
    refine ⟨⟨by decide, fun x => ?_⟩, ⟨by decide, fun x => ?_⟩⟩ <;> cases x <;> decide
  · have e : sched n b = ([.ra, .rb], [.s0, .s1, .s2]) := by simp [sched, h]
    have l : laneAt false n = true := by simp [laneAt, h]
    rw [e, l]
    refine ⟨⟨by decide, fun x => ?_⟩, ⟨by decide, fun x => ?_⟩⟩ <;> cases x <;> decide

/-- After two half-services under the first priority no register holds more than one unit. -/
theorem settled_A : ∀ x, ((hist prioA 2).regs x).stock ≤ 1 := by
  intro x
  cases x <;> decide

/-- After two half-services under the second priority no register holds more than one unit. -/
theorem settled_B : ∀ x, ((hist prioB 2).regs x).stock ≤ 1 := by
  intro x
  cases x <;> decide

/-- **The two priorities keep every count.**  Both services have settled after two half-services,
with no grants, so by `Network.priority_keeps_counts` they end with the same stocks, hands, payment
counts through every side and units collected. -/
theorem same_counts : (hist prioA 2).counts = (hist prioB 2).counts :=
  net.priority_keeps_counts rules noGrant noGrant start laneRule_A laneRule_B sched_lane sched_lane
    (fun _ _ => rfl) settled_A settled_B (fun _ => by simp [noGrant])

/-- **Under the first priority `ra` writes the page of `{0, 1}`.**  After the first half-service,
`ra` holds one page, for the pair `{0, 1}`, written by `ra` at its second credit, and `rb` holds one
page, for the pair `{0, 2}`, written by `rb` at its second credit. -/
theorem pages_A :
    pagesOf (hist prioA 1) .ra = [({0, 1}, .ra, 2)]
      ∧ pagesOf (hist prioA 1) .rb = [({0, 2}, .rb, 2)] :=
  ⟨by decide, by decide⟩

/-- **Under the second priority `rb` writes the page of `{0, 1}`.**  After the first half-service,
`ra` holds one page, for the pair `{0, 2}`, written by `ra`, and `rb` holds one page, for the pair
`{0, 1}`, written by `rb`. -/
theorem pages_B :
    pagesOf (hist prioB 1) .ra = [({0, 2}, .ra, 2)]
      ∧ pagesOf (hist prioB 1) .rb = [({0, 1}, .rb, 2)] :=
  ⟨by decide, by decide⟩

/-- **Another priority can change which register writes a page first** (remark `rem:limits` (b)).
Two services on one network from one opening, under the lane rule with the same schedule and no
grants, differ only in the priority lists of the receivers.  Both have settled after two
half-services and end with the same stocks, hands, payment counts and units collected.  The only
page of the pair of source labels `{0, 1}` in the bank was written by `ra` under the first priority
and by `rb` under the second. -/
theorem priority_changes_writer :
    (hist prioA 2).counts = (hist prioB 2).counts
      ∧ (∀ x, ((hist prioA 2).regs x).stock ≤ 1) ∧ (∀ x, ((hist prioB 2).regs x).stock ≤ 1)
      ∧ writers (hist prioA 2) {0, 1} = [.ra] ∧ writers (hist prioB 2) {0, 1} = [.rb] :=
  ⟨same_counts, settled_A, settled_B, by decide, by decide⟩

end PriorityPages

end OPH.PayRule

assert_no_sorry OPH.PayRule.PriorityPages.laneRule_A
assert_no_sorry OPH.PayRule.PriorityPages.laneRule_B
assert_no_sorry OPH.PayRule.PriorityPages.sched_lane
assert_no_sorry OPH.PayRule.PriorityPages.same_counts
assert_no_sorry OPH.PayRule.PriorityPages.pages_A
assert_no_sorry OPH.PayRule.PriorityPages.pages_B
assert_no_sorry OPH.PayRule.PriorityPages.priority_changes_writer

#print axioms OPH.PayRule.PriorityPages.same_counts
#print axioms OPH.PayRule.PriorityPages.pages_A
#print axioms OPH.PayRule.PriorityPages.pages_B
#print axioms OPH.PayRule.PriorityPages.priority_changes_writer
