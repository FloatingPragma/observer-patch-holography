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

namespace Exit

/-!
Divide the charged Hamiltonian by its common positive hopping J/2,
then subtract the entrance diagonal 1 - 1/(2J). The even interior
diagonal is a = 1 - 1/J, the ordinary odd diagonal b = 1 - 7/(6J).
The exit owner reads z. The diagonal c at its neighbour and d at the
exit itself are arbitrary. These are stationary equations, not a
hypothesis about the measured time of a detector click.
-/

structure Word (R : Type) where
  x0 : R
  x1 : R
  x2 : R
  x3 : R
  x4 : R
  x5 : R
  x6 : R
  x7 : R
  x8 : R
  z : R

def line (a b c d e : R) (x : Word R) : Prop :=
  -x.x1 = e*x.x0 ∧
  c*x.x1-x.x0-x.x2-x.z = e*x.x1 ∧
  a*x.x2-x.x1-x.x3 = e*x.x2 ∧
  b*x.x3-x.x2-x.x4 = e*x.x3 ∧
  a*x.x4-x.x3-x.x5 = e*x.x4 ∧
  b*x.x5-x.x4-x.x6 = e*x.x5 ∧
  a*x.x6-x.x5-x.x7 = e*x.x6 ∧
  b*x.x7-x.x6-x.x8 = e*x.x7 ∧
  -x.x7 = e*x.x8 ∧
  d*x.z-x.x1 = e*x.z

def ray (u : R) : Word R := ⟨u, 0, -u, 0, u, 0, -u, 0, u, 0⟩

theorem persists (b c d u : R) : line 0 b c d 0 (ray u) := by
  simp only [line, ray]
  repeat' apply And.intro
  all_goals grind

variable {a b c d e : R} {x : Word R}

/-- No unseen stationary vector can vanish at the entrance as well. -/
theorem visible (hl : line a b c d e x) (hz : x.z = 0)
    (hn : x ≠ ray 0) : x.x0 ≠ 0 := by
  intro h
  apply hn
  cases x
  simp only [line, ray, Word.mk.injEq] at *
  grind

/-- Left and right constraints plus the middle recurrence give the gain
test. Cancellation holds in particular over the complex numbers. -/
theorem trap (cancel : ∀ u v : R, v ≠ 0 → u*v = 0 → u = 0)
    (hl : line a b c d e x) (hz : x.z = 0) (hn : x ≠ ray 0) :
    e = 0 ∧ a*(a*b-1)*(a*b-3) = 0 ∧ x.x3 = -a*x.x0 := by
  have h0 := visible hl hz hn
  unfold line at hl
  have he : e = 0 := cancel e _ h0 (by grind)
  subst e
  have h2 : x.x2 = -x.x0 := by grind
  have h3 : x.x3 = -a*x.x0 := by grind
  have h4 : x.x4 = (1-a*b)*x.x0 := by grind
  have h5 : x.x5 = a*(2-a*b)*x.x0 := by grind
  have h6 : x.x6 = (3*a*b-a*a*b*b-1)*x.x0 := by grind
  refine ⟨rfl, cancel _ _ h0 ?_, h3⟩
  grind

/-- One further zero reading identifies the tuned line across the
entire family, without specifying the observed energy. -/
theorem second_node (cancel : ∀ u v : R, v ≠ 0 → u*v = 0 → u = 0)
    (hl : line a b c d e x) (hz : x.z = 0) (hn : x ≠ ray 0)
    (h3 : x.x3 = 0) : a = 0 ∧ e = 0 ∧ x = ray x.x0 := by
  have h0 := visible hl hz hn
  obtain ⟨he, _, hx⟩ := trap cancel hl hz hn
  have ha : a = 0 := cancel _ _ h0 (by grind)
  subst a
  subst e
  refine ⟨rfl, rfl, ?_⟩
  cases x
  simp only [line, ray, Word.mk.injEq] at *
  grind

end Exit

namespace Recoil

/-- At one seat, u is the amplitude, s the sum of neighboring amplitudes
and t the sum reached in two hops. Missing neighbors contribute nothing.
Use a signed staggered cost m at this seat, hence -m at each neighbor. -/
theorem finite_square (j m u s t : R) :
    m*(m*u-j*s) - j*(-m*s-j*t) = m*m*u+j*j*t := by grind

/-- v is the second readout of G, t the real boundary cross term, b the
endpoint probability and p the measured squared cosine. Clear quarters.
The two premises expand the square about the fitted centre and evaluate
it by the finite recurrence, respectively. -/
theorem moment_offset (v t b p u j c m a : R)
    (expand : a = 4*v+4*j*t+j*j*b-8*c*u-4*c*j*b+4*c*c)
    (measured : a = 4*m*m+j*j*(4*p-b)) :
    4*v+4*j*t-j*j*(4*p-2*b) = 4*c*(2*u+j*b)+4*(m*m-c*c) := by
  grind

/-- At unit exchange with centre -m, the same measurements give the
half-gap when the corrected first moment is nonzero. -/
theorem packet_inverse (v t b p u m : R)
    (mom : 4*v+4*t-(4*p-2*b) = 4*(-m)*(2*u+b)+4*(m*m-(-m)*(-m))) :
    4*m*(2*u+b) = 4*p-2*b-4*v-4*t := by grind

/-- The measured loss of the neutral signal pays the charged gain and
the connected contact energy. Omitting that term biases the inverse. -/
theorem contact_correction (loss gain adjacent odd j : R)
    (balance : gain-loss+j*odd-adjacent = 0) :
    gain = loss+adjacent-j*odd := by grind

end Recoil

namespace Packet

open Lean.Grind OrderedRing

variable {F : Type} [CommRing F] [LE F] [LT F] [Std.IsLinearOrder F]
  [Std.LawfulOrderLT F] [OrderedRing F]

/-- The tangent at the first positive energy bounds the signed work below.
The transverse momentum and rest mass enter only through r. -/
theorem tangent (r p d a b v : F) (ha : 0 < a) (hb : 0 ≤ b)
    (left : a*a = r*r + p*p) (right : b*b = r*r + (p+d)*(p+d))
    (current : a*v = p) : v*d ≤ b-a := by
  have he : (a*b)^2 - (a*a+p*d)^2 = (r*d)^2 := by grind
  have hn : 0 ≤ (r*d)^2 := sq_nonneg
  have hab : 0 ≤ a*b := mul_nonneg (by grind) hb
  by_cases h : a*b < a*a+p*d
  · have := mul_pos (show 0 < a*a+p*d-a*b by grind)
      (show 0 < a*a+p*d+a*b by grind)
    have hid : (a*a+p*d-a*b)*(a*a+p*d+a*b) = -((r*d)^2) := by grind
    rw [hid] at this
    grind
  by_cases h' : b-a < v*d
  · have := mul_lt_mul_of_pos_left h' ha
    have h1 : a*(b-a) = a*b-a*a := by grind
    have h2 : a*(v*d) = p*d := by grind
    rw [h1,h2] at this
    grind
  grind

/-- Positive mixtures of records preserve each bound with the same d. -/
theorem mix (d v w k l x : F) (hv : v*d ≤ k) (hw : w*d ≤ l)
    (hx : 0 ≤ x) : (v+x*w)*d ≤ k+x*l := by
  have h := mul_le_mul_of_nonneg_left hw hx
  have eq : (v+x*w)*d = v*d+x*(w*d) := by grind
  rw [eq]
  grind

/-- A rise in work with a falling signed velocity forces the final velocity
below the zero of the reader, even if the impulse can be changed arbitrarily. -/
theorem below (x y u d k : F) (order : y < x) (rise : 0 < k)
    (lo : (x-u)*d ≤ k) (hi : k ≤ (y-u)*d) : y < u := by
  have hd : d < 0 := by
    by_cases h : 0 < d
    · have := mul_lt_mul_of_pos_right (show y-u < x-u by grind) h
      grind
    by_cases hz : d = 0
    · have h0 : (y-u)*d = 0 := by grind
      grind
    grind
  by_cases h : 0 ≤ y-u
  · have := mul_nonneg h (show 0 ≤ -d by grind)
    have h' : (y-u)*(-d) = -((y-u)*d) := by grind
    grind
  grind

/-- The two directions cannot share even an unknown velocity zero. -/
theorem mirrors (x y z t u d f k l : F)
    (fall : y < x) (rise : z < t) (split : t ≤ y)
    (kp : 0 < k) (km : 0 < l)
    (lp : (x-u)*d ≤ k) (hp : k ≤ (y-u)*d)
    (lm : (z-u)*f ≤ l) (hm : l ≤ (t-u)*f) : False := by
  have a := below x y u d k fall kp lp hp
  have b := below (-z) (-t) (-u) (-f) l (by grind) km
    (by rw [show (-z - -u)*(-f) = (z-u)*f by grind]; exact lm)
    (by rw [show (-t - -u)*(-f) = (t-u)*f by grind]; exact hm)
  grind

end Packet

end ReciprocalSeam.ChargedBand
