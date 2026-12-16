import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The interior three-slot comparison after removing the common electric phase.
Enumerate the active neighbour first, the centre second and the other neighbour
last. Reversing the physical triple exchanges the matching convention. The two
echo quadratures and the choice of reference are inputs to this algebra. -/

namespace ReciprocalSeam.ProbeBalance
open Complex
noncomputable section

abbrev Wave (α : Type*) := α → α → α → ℂ
variable {α : Type*}

def X (f : Wave α) : Wave α := fun a b c => (f a b c - f b a c)/2
def Y (f : Wave α) : Wave α := fun a b c => (f a b c - f a c b)/2

/-- z = i for the forward gate and z = -i for its adjoint. -/
def gate (P : Wave α → Wave α) (z : ℂ) (f : Wave α) : Wave α :=
  fun a b c => f a b c - (1+z) * P f a b c

def echo (f : Wave α) : Wave α := gate X (-I) (gate Y (-I) f)
def reverseEcho (f : Wave α) : Wave α := gate Y I (gate X I f)

/-- Identity plus the imaginary Hermitian part minus the real Hermitian part. -/
def W (f : Wave α) : Wave α := fun a b c =>
  f a b c - I * (echo f a b c - reverseEcho f a b c)/2 -
    (echo f a b c + reverseEcho f a b c)/2

def energy (f : Wave α) : Wave α := fun a b c =>
  X f a b c + 2 * gate X (-I) (Y (gate X I f)) a b c

def pressure (f : Wave α) : Wave α := fun a b c =>
  energy f a b c - X f a b c - Y f a b c

/-- Signed average of all six permutations of the three slots. -/
def alternating (f : Wave α) : Wave α := fun a b c =>
  (f a b c + f b c a + f c a b - f b a c - f a c b - f c b a)/6

theorem projector (f : Wave α) : alternating (alternating f) = alternating f := by
  funext a b c
  unfold alternating
  ring

theorem sandwich (f : Wave α) (a b c : α) :
    4 * X (Y (X f)) a b c = X f a b c + 3 * alternating f a b c := by
  unfold X Y alternating
  ring

/-- Equality of actions on every input amplitude, with the correction for
three distinct labels. Linearity gives the same relation for mixtures. -/
theorem balance (f : Wave α) (a b c : α) :
    W f a b c = 3/2 * energy f a b c - pressure f a b c -
      3/2 * alternating f a b c := by
  unfold W echo reverseEcho pressure energy gate X Y alternating
  ring_nf
  simp only [I_sq, I_pow_three]
  ring

theorem binary (f : Wave Bool) (a b c : Bool) :
    W f a b c = 3/2 * energy f a b c - pressure f a b c := by
  rw [balance]
  unfold alternating
  cases a <;> cases b <;> cases c <;> ring

/-- A basis input with three different letters gives a deficit of 1/4. -/
theorem distinct [DecidableEq α] (a b c : α)
    (ab : a ≠ b) (bc : b ≠ c) (ac : a ≠ c) :
    let f : Wave α := fun i j k => if i = a ∧ j = b ∧ k = c then 1 else 0
    W f a b c = 3/2 * energy f a b c - pressure f a b c - 1/4 := by
  dsimp only
  rw [balance]
  simp only [alternating, ab.symm, bc.symm, ac.symm, false_and, true_and, ↓reduceIte]
  ring

assert_no_sorry distinct
assert_no_sorry projector
assert_no_sorry sandwich
assert_no_sorry balance
assert_no_sorry binary

end
end ReciprocalSeam.ProbeBalance
