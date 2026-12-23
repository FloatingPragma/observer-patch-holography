import ObserverPatchHolography.CoreAxioms

/-! A2 on arbitrary partial journals, including missing addresses. A location
is a marked address across refinements. A coordinate can be a slot, column
and extended port, or the internal sign table at an authorised handoff. -/

namespace Rays
open OPH.CoreAxioms
set_option autoImplicit false

variable {I A C V : Type}
abbrev Book (A C V : Type) := A → Option (C → V)

structure Charts (I A C : Type) where
  frame : I → A → C ≃ C
  sees : I → A → Bool

variable (c : Charts I A C)

def crossAt (s r : I) (a : A) : C ≃ C :=
  (c.frame r a).trans (c.frame s a).symm

theorem triple (r s u : I) (a : A) (x : C) :
    crossAt c r s a (crossAt c s u a x) = crossAt c r u a x := by
  simp [crossAt]

def interpret (r : I) (d : Book A C V) : Book A C V :=
  fun a => if c.sees r a then
    (d a).map (fun w j => w ((c.frame r a).symm j))
  else none

def carry (s r : I) (d : Book A C V) : Book A C V :=
  fun a => if c.sees s a && c.sees r a then
    (d a).map (fun w j => w (crossAt c s r a j))
  else none

def restrictTo (r : I) (b : Book A C V) : Book A C V :=
  fun a => if c.sees r a then b a else none

def meaning : MeaningNaturality (Book A C V) (Book A C V) I where
  interpret := interpret c
  dataTransport := carry c
  meaningTransport := fun _ r => restrictTo c r
  natural r s d := by
    funext a
    cases hs : c.sees s a <;> cases hr : c.sees r a <;> cases hd : d a <;>
      simp [interpret, carry, restrictTo, hs, hr, hd, crossAt]

#print axioms triple
#print axioms meaning
end Rays
