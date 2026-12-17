import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

/-! Two internal orders on each pair. The first bit changes on global
exchange of colours 2 and 3. The second bit names the weak order. -/

namespace ReciprocalSeamV4.LocalStrands

variable {R : Type}

abbrev Entry (R : Type) := Bool → Bool → Bool → Bool → R

def Invariant (M : Entry R) : Prop :=
  ∀ a i b j, M (!a) i (!b) j = M a i b j

/-- Colour interchange reduces a Hermitian comparison to its two top
blocks, each Hermitian under the supplied conjugation. -/
theorem blocks (M : Entry R) (c : R → R)
    (h : Invariant M) (adj : ∀ a i b j, M a i b j = c (M b j a i)) :
    ∀ b i j, M false i b j = c (M false j b i) := by
  intro b i j
  cases b
  · exact adj false i false j
  · exact (adj false i true j).trans (congrArg c (h false j true i))

/-- Agreement on those two blocks suffices for every comparison entry. -/
theorem determined (M N : Entry R) (h : Invariant M) (k : Invariant N)
    (agree : ∀ i b j, M false i b j = N false i b j) : M = N := by
  funext a i b j
  cases a
  · exact agree i b j
  · cases b
    · exact (h false i true j).trans ((agree i true j).trans (k false i true j).symm)
    · exact (h false i false j).trans ((agree i false j).trans (k false i false j).symm)

/-- A terminal test on an unmarked copy gives the same answers for
either global colour assignment if the readout is invariant. -/
theorem exchange [CommRing R] {ι : Type} [Fintype ι] (π : ι ≃ ι)
    (p f : ι → R) (fixed : ∀ i, f (π i) = f i) :
    (∑ i, p (π i) * f i) = ∑ i, p i * f i := by
  calc
    _ = ∑ i, p (π i) * f (π i) := by simp only [fixed]
    _ = _ := Equiv.sum_comp π (fun i => p i * f i)

assert_no_sorry blocks
assert_no_sorry determined
assert_no_sorry exchange

end ReciprocalSeamV4.LocalStrands
