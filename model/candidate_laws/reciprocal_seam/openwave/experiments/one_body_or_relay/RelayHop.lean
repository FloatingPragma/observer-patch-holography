/-
Finite statements behind the test "one body or a relay" (row 02, Step 1) on Reciprocal Seam. Check from the
RER root with

  (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/RelayHop.lean)

Two replicas of one preparation differ by one sharp load at one owner `h`. Both serve the same contact
`(h, p)` with the guarded primary service. Loads: 0 vacancy, 1 single, 2 double (SPEC.md).
(1) The differing reading leaves `h` at this contact exactly when the guard flags of the two replicas differ.
(2) At such a hop the replica that stays quiet holds a single at `h`, and it holds a vacancy or a double at `p`.
(3) After the hop the replica that wrote holds singles at both owners, the quiet replica is unchanged, and
    the difference at `p` has the sign it had at `h`.
(4) A single never takes part in a strict write.
(5) Guard and service do not depend on which owner of the contact is named first, so (1) to (3) hold for
    either orientation of the contact.
Every statement below is about one contact. The statement for a whole pass is `services_keep_single`
(../../premises/free_body/FreeBodyCensus.lean): under any finite list of guarded services a load-one label
stays at its site. With (4), the replica that holds the load-one stock at the launch owner is quiet at every
contact of that owner; with (2), each hop away from an owner is written by the replica that holds no single
there. That the two replicas write alternate hops along a path of several hops follows from (2) and (3) hop
by hop; this composition is argued in the README beside this file and is not formalized here.
-/
import Mathlib.Tactic

namespace ReciprocalSeam.RelayHop

abbrev Load := Fin 3

/-- The coarse guard on sharp loads: a double beside a vacancy. -/
def strict (p : Load × Load) : Bool := (p == (0, 2)) || (p == (2, 0))

/-- The completed guarded service on sharp loads. -/
def repair (p : Load × Load) : Load × Load := if strict p then (1, 1) else p

/-- The two replicas differ by one load at an owner. -/
def oneApart (a c : Load) : Bool := (a.val + 1 == c.val) || (c.val + 1 == a.val)

/-- (1) With loads `a` and `c` at `h` in the two replicas and the common load `b` at `p`: the two
replicas agree at `h` after the service exactly when their guard flags differ. -/
theorem hop_iff_flags_differ : ∀ a c b : Load, oneApart a c = true →
    ((repair (a, b)).1 = (repair (c, b)).1 ↔ strict (a, b) ≠ strict (c, b)) := by
  decide

/-- (2) At a hop the quiet replica holds a single at the owner that the difference leaves, and a vacancy
or a double at the owner that it reaches. -/
theorem quiet_replica_holds_single : ∀ a c b : Load, oneApart a c = true →
    strict (a, b) = true → strict (c, b) = false → c = 1 ∧ b ≠ 1 := by
  decide

/-- (3) After a hop the writing replica holds singles at both owners, the quiet replica is unchanged,
and the difference at the reached owner has the sign it had at the owner it left. -/
theorem after_hop : ∀ a c b : Load, oneApart a c = true →
    strict (a, b) = true → strict (c, b) = false →
    repair (a, b) = (1, 1) ∧ repair (c, b) = (c, b) ∧
    ((repair (c, b)).2.val + a.val = (repair (a, b)).2.val + c.val) := by
  decide

/-- (4) A single never takes part in a strict write, at either end. -/
theorem strict_has_no_single : ∀ a b : Load, strict (a, b) = true → a ≠ 1 ∧ b ≠ 1 := by
  decide

/-- Without a hop both replicas keep their loads at `h`, or both write the same pair: if the flags agree,
the difference stays at `h` with its sign, and the replicas agree at `p`. -/
theorem no_hop_keeps_difference : ∀ a c b : Load, oneApart a c = true →
    strict (a, b) = strict (c, b) →
    (repair (a, b)).1 = a ∧ (repair (c, b)).1 = c ∧ (repair (a, b)).2 = (repair (c, b)).2 := by
  decide

/-- (5) The guard does not depend on which owner of the contact is named first. -/
theorem strict_symm : ∀ a b : Load, strict (a, b) = strict (b, a) := by
  decide

/-- (5) The service of the reversed contact is the reversed service. -/
theorem repair_symm : ∀ a b : Load, repair (b, a) = ((repair (a, b)).2, (repair (a, b)).1) := by
  decide

/-- (1) and (2) with the differing owner named second. -/
theorem hop_second_owner : ∀ a c b : Load, oneApart a c = true →
    ((repair (b, a)).2 = (repair (b, c)).2 ↔ strict (b, a) ≠ strict (b, c)) ∧
    (strict (b, a) = true → strict (b, c) = false → c = 1 ∧ b ≠ 1) := by
  decide

end ReciprocalSeam.RelayHop

#print axioms ReciprocalSeam.RelayHop.hop_iff_flags_differ
#print axioms ReciprocalSeam.RelayHop.quiet_replica_holds_single
#print axioms ReciprocalSeam.RelayHop.after_hop
#print axioms ReciprocalSeam.RelayHop.strict_has_no_single
#print axioms ReciprocalSeam.RelayHop.no_hop_keeps_difference
#print axioms ReciprocalSeam.RelayHop.strict_symm
#print axioms ReciprocalSeam.RelayHop.repair_symm
#print axioms ReciprocalSeam.RelayHop.hop_second_owner
