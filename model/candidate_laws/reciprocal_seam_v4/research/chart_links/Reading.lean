import Init

/-!
Scalar consequences of the trivalent comparisons.
The finite matrix and trace certificates are in exact.py.
-/
namespace ReciprocalSeam.ChartLinks
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At the common return the five-cycle and the half-turn set a single price. -/
theorem ringPrice (g c x y : F) (hp : y = 2*c*x) :
    g*(3*x-y-x) = 2*g*(1-c)*x := by
  rw [hp]
  grind

/-- At 20 the numerator of the spectral indicator has this integer value. -/
theorem indicator (z : F) (h : z = 20) :
    z*(z^2-20*z+60)*(z^2-20*z+80) = 96000 := by
  rw [h]
  grind

/-- Odd parity requires the coefficient of an involutive half turn to square to -1. -/
theorem bridge (a : F) (h : a^2*(-1) = 1) : a^2 = -1 := by grind

/-- The measured field and signed switch work determine the price per arrival. -/
theorem work (p m d g z : F)
    (h : p*m + p*d + g*(1-(2*z-1)) = g) :
    p*m = g*(2*z-1)-p*d := by grind

/-- Opposed fields eliminate the electric term without calibration of its magnitude. -/
theorem opposite (p q m d g z w : F)
    (ha : p*(m+d) = g*z) (hb : q*(m-d) = g*w) :
    2*p*q*m = g*(q*z+p*w) := by
  calc
    _ = q*(p*(m+d))+p*(q*(m-d)) := by grind
    _ = _ := by rw [ha, hb]; grind

/-- The shift is visible separately even though a promotion cancels it. -/
theorem pair (m shift : F) : (m+shift)+(m-shift) = 2*m := by grind

/-- The observed amplitude ratio and beat fix the two coefficients. -/
theorem beat (e m b r : F) (he : e^2=m^2+b^2) (hr : m=r*b) :
    e^2 = (1+r^2)*b^2 ∧ m^2*(1+r^2) = r^2*e^2 := by
  rw [he, hr]
  constructor <;> grind

/-- The two comparison signs erase address dependence after equal exposure. -/
theorem echo (g a t : F) :
    t*(3*g-a) + t*(3*g+a) = 6*t*g := by grind

end ReciprocalSeam.ChartLinks
