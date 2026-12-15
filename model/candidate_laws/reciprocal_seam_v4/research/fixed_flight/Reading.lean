import Init

/-!
Scalar identities for the two-bank reader. The choice of detector, wave
support, sign branch and statistical bounds are separate hypotheses.
-/
namespace ReciprocalSeam.FixedFlight
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Let D = u + i v, A = c - i m s and B = -i g D s.
The visible real part of D A conj(B) determines the signed price ratio. -/
theorem signed (m g c s u v : F) :
    g*(u*(c*g*v*s + m*s*g*u*s) - v*(c*g*u*s - m*s*g*v*s)) =
      m*((g*v*s)^2 + (g*u*s)^2) := by grind

/-- A common mean shifts both diagonal blocks. The difference sets the motion. -/
theorem offset (z a b m w : F) (mean : 2*w = a+b)
    (diff : 2*m = 2*z+a-b) :
    2*(m+w) = 2*(z+a) ∧ 2*(w-m) = 2*(b-z) := by
  constructor <;> grind

/-- Fourier differencing of four affine readings cancels the baseline. -/
theorem opposite (d k x : F) : (d+k*x)-(d-k*x) = 2*k*x := by grind

/-- Two complex amplitudes with the same unknown gain and phase.
Here x and y denote the phase factor and its conjugate and v
the conjugate of the desired complex contrast. -/
theorem reversed (x y v p q : F) (unit : x*y = 1) :
    (p*x*v)*(q*y*v) = p*q*v^2 := by
  calc
    _ = p*q*v^2*(x*y) := by grind
    _ = _ := by rw [unit]; grind

def det (a b c d : F) : F := a*d-b*c

/-- Alternating the two inputs removes the background and every single-source term. -/
theorem twoInputs (a b c d e f g h i j k l : F) :
    det (a+e+i) (b+f+j) (c+g+k) (d+h+l)
      - det (a+e) (b+f) (c+g) (d+h)
      - det (a+i) (b+j) (c+k) (d+l)
      + det a b c d = e*l+h*i-f*k-g*j := by
  unfold det
  grind

/-- Peak p and runner-up q eliminate the angular coupling with equal rates. -/
theorem visibility (p q c g z : F) (bearing : q = p*c^2)
    (lower : z = g-g*c) : p*(g-z)^2 = q*g^2 := by
  rw [lower, bearing]
  grind

end ReciprocalSeam.FixedFlight
