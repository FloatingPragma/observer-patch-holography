import Mathlib.Logic.Function.Basic

namespace OPH.RegionalCopy

/-- On the tested preparations, every distinction of the second reader
is a distinction of the first. No probabilities enter this relation. -/
def Determines {Ω A B : Type*} (a : Ω → A) (b : Ω → B) : Prop :=
  ∀ i j, a i = a j → b i = b j

theorem trans {Ω A B C : Type*} {a : Ω → A} {b : Ω → B} {c : Ω → C}
    (ab : Determines a b) (bc : Determines b c) : Determines a c :=
  fun i j hij => bc i j (ab i j hij)

/-- Appending an internally computed transcript and erasing it preserve
the partition, including all probabilities of its classes. -/
theorem append_transcript {Ω A B : Type*} (r : Ω → A) (copy : A → B) :
    Determines r (fun w => (r w, copy (r w))) ∧
    Determines (fun w => (r w, copy (r w))) r := by
  constructor
  · intro i j hij
    exact congrArg (fun x => (x, copy x)) hij
  · intro i j hij
    exact congrArg Prod.fst hij

/-- A common observable cannot split preparations merged by either reader. -/
theorem common_blind {Ω A B Z : Type*} (a : Ω → A) (b : Ω → B) (z : Ω → Z)
    (az : Determines a z) (bz : Determines b z) (i j : Ω)
    (blind : a i = a j ∨ b i = b j) : z i = z j :=
  blind.elim (az i j) (bz i j)

/-- Selection criterion on a support where two distinct observers can read
the entire regional class after an internal copy. The hypotheses say that
the original selection uses recorded distinctions, copying alone creates
no new selected distinction, and the later selection includes every
question which both enrolled observers can answer. -/
theorem select_full_on_support {Ω R S T A B : Type*}
    (region : Ω → R) (before : Ω → S) (after : Ω → T) (a : Ω → A) (b : Ω → B)
    (recorded : Determines region before) (copy_no_new : Determines before after)
    (readA : Determines a region) (readB : Determines b region)
    (include_shared : ∀ q : Ω → R, Determines a q → Determines b q → Determines after q) :
    Determines region before ∧ Determines before region :=
  ⟨recorded, trans copy_no_new (include_shared region readA readB)⟩

end OPH.RegionalCopy
