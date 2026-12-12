import Lean

/-!
Two-slot electric meter. V U L D are coded 0 1 2 3.
All terminal flag probabilities have denominator two. Both probe
sequences end in (I + i Swap) / sqrt 2 up to a common phase.
The entries below are eight times the resulting effects.
-/
namespace ReciprocalSeam.WeakElectric

abbrev Letter := Fin 4

def n (a : Letter) : Nat := a.val / 2
def load (a : Letter) : Nat := n a + a.val % 2

/-- Twice the chance of a nonzero signed change for a full swap
with V, a strict service with D or a strict service with V. -/
def send (a : Letter) : Int := 2 * (n a : Int)
def hole (a : Letter) : Int := if a.val = 0 then 1 else 0
def double (a : Letter) : Int := if a.val = 3 then 1 else 0

def electric (a b : Letter) : Int := (2 - send a) * send b
def material (a b : Letter) : Int :=
  2 * hole a * (2 - send b) - 4 * hole a * hole b +
  2 * send a * double b - 4 * double a * double b

def diag (w : Letter → Letter → Int) (a b : Letter) : Int :=
  w a b + w b a

/-- Matrix entry ab,ba from applying the phase i^(f a) before mixing.
The pair contains the real and imaginary integer numerators respectively. -/
def cross (w : Letter → Letter → Int) (f : Letter → Nat) (a b : Letter) : Int × Int :=
  let d := w a b - w b a
  match (5 + f b - f a) % 4 with
  | 0 => (d, 0)
  | 1 => (0, d)
  | 2 => (-d, 0)
  | _ => (0, -d)

/-- For each distinct pair the matrix is four times [[1,-1],[-1,1]].
For coincident letters every scored combination vanishes. No other
off-diagonal entries can occur since the mixer only interchanges a,b. -/
theorem odd :
    ∀ a b : Letter,
    let target : Int := if a = b then 0 else 4
    let x := cross electric n a b
    let y := cross material load a b
    diag electric a b + diag material a b = target ∧
    x.1 + y.1 = -target ∧ x.2 + y.2 = 0 := by
  decide +kernel

end ReciprocalSeam.WeakElectric
