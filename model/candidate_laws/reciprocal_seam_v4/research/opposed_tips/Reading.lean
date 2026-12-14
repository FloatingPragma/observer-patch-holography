import Init

/-!
Scalar consequences of the paired comparisons and the two current flags.
The matrices and the scope of the operator identities are given in CONTACTS.md.
-/
namespace ReciprocalSeam.OpposedTips
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Opposed integer backgrounds, including the initial field on the idle link. -/
theorem fields (f : F) :
    (f+3)^2-f^2 + ((-3-f)+3)^2-(-3-f)^2 = 0 := by grind

/-- Two nonnegative comparisons (for signs) relative to their parked sum. -/
theorem flags (g z u : F) :
    g*(1+z) + g*(1-z*u) - 2*g = g*z*(1-u) := by grind

/-- Cancellation on the first input in a single spin block. -/
theorem square (m d b x y : F) :
    m*(m*x+d*y)+d*(b*x-m*y) = (m^2+d*b)*x := by grind

/-- Squared sine and cosine contributions after anticommuting the three axes. -/
theorem spatial (x y z a b c : F)
    (hx : x^2+(1-a)^2=1) (hy : y^2+(1-b)^2=1) (hz : z^2+(1-c)^2=1) :
    x^2+y^2+z^2+(a+b+c)^2 = 2*(a+b+c+a*b+a*c+b*c) := by grind

/-- The measured spin average removes the oscillation term odd in spin. -/
theorem current (g m s c w t z j : F)
    (hz : z=2*g^2*(1-c)*w)
    (hj : j=(2*g*m*s*w+t)+(2*g*m*s*w-t)) :
    g*(1-c)*j = 2*m*s*z := by
  rw [hj, hz]
  grind

/-- A scaled rest reading and the independent work of a finite impulse. -/
theorem recoil (m w u : F) (h : (m+w)^2=m^2+u) :
    w*(2*m+w)=u := by grind

/-- A common shift of the active seats can evade the local arrival test. -/
theorem shift (m a : F) : (m+a)+(m-a)=2*m := by grind

end ReciprocalSeam.OpposedTips
