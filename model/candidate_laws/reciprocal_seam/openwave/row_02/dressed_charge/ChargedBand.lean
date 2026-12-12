import Lean

/-!
On the open charged arm, frequencies are scaled by the hopping t = J/2
after removal of the common centre. The two boundary conditions copy the
first and last amplitudes to the missing neighbors. Integer energy tests
below instead use units of 1/72 of the neutral exchange energy.
-/
namespace ReciprocalSeam.ChargedBand

variable {R : Type} [Lean.Grind.CommRing R]

/-- Apply the even recurrence, then the odd one. -/
def pair (m z : R) (u : R × R) : R × R :=
  let v := (m-z)*u.1 - u.2
  ((-m-z)*v-u.1, v)

def tr (m z : R) : R := z*z-m*m-2

theorem pair_square (m z : R) (u : R × R) :
    pair m z (pair m z u) =
      (tr m z * (pair m z u).1 - u.1, tr m z * (pair m z u).2 - u.2) := by
  apply Prod.ext <;> simp only [pair, tr] <;> grind

def ends (m z : R) : Nat → R × R
  | 0 => (1,1)
  | n+1 => pair m z (ends m z n)

def mismatch (m z : R) (n : Nat) : R :=
  (ends m z n).1 - (ends m z n).2

def wave (x : R) : Nat → R
  | 0 => 0
  | 1 => 1
  | n+2 => x * wave x (n+1) - wave x n

/-- Both exceptional lines must be kept alongside the paired waves. -/
theorem open_arm (m z : R) (n : Nat) :
    mismatch m z n = wave (tr m z) n * (z*z + 2*z - m*m) := by
  suffices ∀ k, mismatch m z k = wave (tr m z) k * (z*z + 2*z - m*m) ∧
      mismatch m z (k+1) = wave (tr m z) (k+1) * (z*z + 2*z - m*m) from (this n).1
  intro k
  induction k with
  | zero =>
    simp only [mismatch, ends, pair, wave]
    constructor <;> grind
  | succ k ih =>
    refine ⟨ih.2, ?_⟩
    have h : mismatch m z (k+2) =
        tr m z * mismatch m z (k+1) - mismatch m z k := by
      simp only [mismatch, ends, pair_square]
      grind
    rw [h, ih.1, ih.2, wave]
    grind

/-- Eliminate an unknown common energy zero from three moving readings.
The inverse divides only when the measured determinant u*b - w*a is nonzero. -/
theorem moving_inverse (e u w v a b : R)
    (hu : 2*e*u + u*u = v*a) (hw : 2*e*w + w*w = v*b) :
    2*e*(u*b-w*a) = a*w*w-b*u*u ∧
    v*(u*b-w*a) = u*w*(w-u) := by
  constructor <;> grind

/-- On the held moving plane a real quarter turn anticommutes with the
centred symmetric block. -/
def block (m k : R) (u : R × R) : R × R :=
  (m*u.1+k*u.2, k*u.1-m*u.2)

def turn (u : R × R) : R × R := (-u.2, u.1)

theorem echo_sign (m k : R) (u : R × R) :
    turn (block m k u) = (-(block m k (turn u)).1, -(block m k (turn u)).2) := by
  apply Prod.ext <;> simp only [turn, block] <;> grind

theorem squared_line (m k : R) (u : R × R) :
    block m k (block m k u) = ((m*m+k*k)*u.1, (m*m+k*k)*u.2) := by
  apply Prod.ext <;> simp only [block] <;> grind

theorem step_energy (b : Int) :
    b*b - (b-3)*(b-3) = 3*(2*b-3) := by grind

theorem integer_floor (b : Int) : 1 ≤ (2*b-3).natAbs := by omega

/-- A sharp integer field contributes an even integer in units of 1/72.
The mid-point of alternating cuts does not, even after any integer multiple
of half an exchange unit. -/
theorem no_sharp_center (s b h blank : Int) :
    2*s + 3*(2*b-3) + 36*h ≠ 2*blank := by omega

end ReciprocalSeam.ChargedBand
