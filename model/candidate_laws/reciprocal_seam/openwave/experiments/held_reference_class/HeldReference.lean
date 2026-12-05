-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/HeldReference.lean)
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.Group.Pi.Basic
import Mathlib.Tactic.Abel

/-! The class of a held reference under the enclosure theorem (experiment E12a, link 9 of the row 12 solution).
Corollaries of the enclosure theorem for a home that holds a stock and a held reference. `rim`, `localTurn` and
`enclosing_turn` are copied verbatim from
`model/candidate_laws/reciprocal_seam/openwave/row_12/StringEndpoint.lean`, a file outside the library with no
import path. Vertices are owners, an oriented edge carries a seam reading, `stock v` is the calibrated reading of
the stock that owner `v` holds and `reference v` the declared reading of its held reference. Every statement is
conditional on the Gauss comparison at every owner, the hypothesis `balance`. The file proves no balance of a
preparation and fixes no reading of a held reference. -/

open scoped BigOperators
namespace ReciprocalSeam.HeldReference

variable {V E A : Type*} [DecidableEq V] [Fintype E] [AddCommGroup A]

def rim (start finish : E → V) (turn : E → A) (region : Finset V) : A :=
  ∑ e, ((if start e ∈ region then turn e else 0) -
        (if finish e ∈ region then turn e else 0))

def localTurn (start finish : E → V) (turn : E → A) (v : V) : A :=
  ∑ e, ((if start e = v then turn e else 0) -
        (if finish e = v then turn e else 0))

theorem enclosing_turn (start finish : E → V) (turn : E → A)
    (charge : V → A) (balance : ∀ v, localTurn start finish turn v = charge v)
    (region : Finset V) :
    rim start finish turn region = ∑ v ∈ region, charge v := by
  symm
  simp_rw [← balance, localTurn]
  rw [Finset.sum_comm]
  unfold rim
  apply Finset.sum_congr rfl
  intro e _
  simp [Finset.sum_sub_distrib, Finset.sum_ite_eq]

/-- Two terms of one preparation carry the same seam readings, and each satisfies the Gauss comparison with its own
stock and reference readings. Then at every owner the two reference readings differ by minus the difference of the
two stock readings: the reference reads a constant of the owner minus the stock reading. The constant is free. -/
theorem reference_conjugate_up_to_constant (start finish : E → V) (turn : E → A)
    (stock₁ stock₂ ref₁ ref₂ : V → A)
    (balance₁ : ∀ v, localTurn start finish turn v = stock₁ v + ref₁ v)
    (balance₂ : ∀ v, localTurn start finish turn v = stock₂ v + ref₂ v) (h : V) :
    ref₁ h - ref₂ h = -(stock₁ h - stock₂ h) := by
  have e : stock₁ h + ref₁ h = stock₂ h + ref₂ h := (balance₁ h).symm.trans (balance₂ h)
  have z : ref₁ h - ref₂ h + (stock₁ h - stock₂ h) = 0 := by
    have d : stock₁ h + ref₁ h - (stock₂ h + ref₂ h) = 0 := sub_eq_zero.mpr e
    rw [← d]
    abel
  exact eq_neg_of_add_eq_zero_left z

/-- The stopped declaration. With uncharged references, two balanced terms whose stocks read differently at an
owner carry different seam readings around that owner, so the seams record the level of the stock. -/
theorem uncharged_reference_records_the_stock (start finish : E → V) (turn₁ turn₂ : E → A)
    (stock₁ stock₂ : V → A)
    (balance₁ : ∀ v, localTurn start finish turn₁ v = stock₁ v)
    (balance₂ : ∀ v, localTurn start finish turn₂ v = stock₂ v) (h : V)
    (different : stock₁ h ≠ stock₂ h) :
    rim start finish turn₁ {h} ≠ rim start finish turn₂ {h} := by
  rw [enclosing_turn start finish turn₁ stock₁ balance₁, enclosing_turn start finish turn₂ stock₂ balance₂,
    Finset.sum_singleton, Finset.sum_singleton]
  exact different

/-- One opening for two terms whose stocks read differently at an owner, with uncharged references, fails the Gauss
comparison on at least one of the two terms. The enclosure theorem has no hypothesis to start from on such an
opening. -/
theorem common_opening_with_uncharged_references_is_unbalanced (start finish : E → V) (turn : E → A)
    (stock₁ stock₂ : V → A) (h : V) (different : stock₁ h ≠ stock₂ h) :
    ¬ ((∀ v, localTurn start finish turn v = stock₁ v) ∧ (∀ v, localTurn start finish turn v = stock₂ v)) := by
  rintro ⟨balance₁, balance₂⟩
  exact different ((balance₁ h).symm.trans (balance₂ h))

/-- A reference that reads a constant of its home minus the stock: every region encloses the sum of the constants
of its homes, whatever the stocks read. -/
theorem constant_reference_region_reads_constants (start finish : E → V) (turn : E → A)
    (stock reference constant : V → A)
    (balance : ∀ v, localTurn start finish turn v = stock v + reference v)
    (region : Finset V) (shifted : ∀ v ∈ region, reference v = constant v - stock v) :
    rim start finish turn region = ∑ v ∈ region, constant v := by
  rw [enclosing_turn start finish turn (fun v => stock v + reference v) balance]
  apply Finset.sum_congr rfl
  intro v hv
  rw [shifted v hv]
  abel

/-- Conjugate references before any booking, the case of constant zero: every region of homes whose references
read minus their stocks encloses zero. -/
theorem conjugate_reference_region_reads_zero (start finish : E → V) (turn : E → A)
    (stock reference : V → A)
    (balance : ∀ v, localTurn start finish turn v = stock v + reference v)
    (region : Finset V) (conjugate : ∀ v ∈ region, reference v = -stock v) :
    rim start finish turn region = 0 := by
  rw [enclosing_turn start finish turn (fun v => stock v + reference v) balance]
  apply Finset.sum_eq_zero
  intro v hv
  rw [conjugate v hv]
  abel

/-- Uncharged references before any booking: the cut around one home reads its stock. -/
theorem uncharged_reference_home_reads_stock (start finish : E → V) (turn : E → A)
    (stock reference : V → A)
    (balance : ∀ v, localTurn start finish turn v = stock v + reference v)
    (home : V) (uncharged : reference home = 0) :
    rim start finish turn {home} = stock home := by
  rw [enclosing_turn start finish turn (fun v => stock v + reference v) balance, Finset.sum_singleton,
    uncharged, add_zero]

/-- Conjugate references while a booked exchange holds: the stocks of `home` and `neighbour` have changed places
and both references stayed. The cut around the home reads the incoming stock minus its own, the neighbour's cut
the opposite. With a neutral incoming stock the home reads minus its stock and the neighbour reads that stock. -/
theorem booked_exchange_cuts (start finish : E → V) (turn : E → A)
    (stock moved reference : V → A) (home neighbour : V)
    (at_home : moved home = stock neighbour) (at_neighbour : moved neighbour = stock home)
    (balance : ∀ v, localTurn start finish turn v = moved v + reference v)
    (conjugate_home : reference home = -stock home)
    (conjugate_neighbour : reference neighbour = -stock neighbour) :
    rim start finish turn {home} = stock neighbour - stock home ∧
      rim start finish turn {neighbour} = stock home - stock neighbour := by
  constructor
  · rw [enclosing_turn start finish turn (fun v => moved v + reference v) balance, Finset.sum_singleton,
      at_home, conjugate_home, sub_eq_add_neg]
  · rw [enclosing_turn start finish turn (fun v => moved v + reference v) balance, Finset.sum_singleton,
      at_neighbour, conjugate_neighbour, sub_eq_add_neg]

end ReciprocalSeam.HeldReference

#print axioms ReciprocalSeam.HeldReference.reference_conjugate_up_to_constant
#print axioms ReciprocalSeam.HeldReference.uncharged_reference_records_the_stock
#print axioms ReciprocalSeam.HeldReference.common_opening_with_uncharged_references_is_unbalanced
#print axioms ReciprocalSeam.HeldReference.constant_reference_region_reads_constants
#print axioms ReciprocalSeam.HeldReference.conjugate_reference_region_reads_zero
#print axioms ReciprocalSeam.HeldReference.uncharged_reference_home_reads_stock
#print axioms ReciprocalSeam.HeldReference.booked_exchange_cuts
