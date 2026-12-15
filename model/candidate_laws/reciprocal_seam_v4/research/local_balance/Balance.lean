import Init

/-!
Scalar implications for the local receiver. The guide, filled
preparation, phase settings and counting assumptions are separate.
-/
namespace ReciprocalSeam.LocalBalance
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Admission and directed transfer eliminate the travelling price. -/
theorem currentPrice (m h p j e : F) (hp : (2*p-1)*e = m) (hj : j*e = h) :
    m*j = h*(2*p-1) := by
  rw [← hp, ← hj]
  grind

/-- Include the refusals in the mean work. Multiply by e to avoid division. -/
theorem meanWork (m h p e : F) (hp : (2*p-1)*e = m) (he : e^2 = m^2+2*h^2) :
    e*(p*(e-m)+(1-p)*(e+m)) = 2*h^2 := by
  calc
    _ = e^2-m*((2*p-1)*e) := by grind
    _ = _ := by rw [he, hp]; grind

/-- The factor on every residual amplitude is the starting failure
probability times the supplied unit phase. -/
theorem phaseStep (z q : F) (hz : z^2-z+1 = 0) :
    1+(z-1)*(q+(1-q)*z) = z*q := by
  calc
    _ = z*q+(1-q)*(z^2-z+1) := by grind
    _ = _ := by rw [hz]; grind

/-- Evaluate the norm square using the phase and its conjugate. -/
theorem refusal (z w q : F) (unit : z*w = 1) :
    q*(z*q)*(w*q) = q^3 := by
  calc
    _ = q^3*(z*w) := by grind
    _ = _ := by rw [unit]; grind

/-- The first two doubled stops eliminate the unknown current amplitude. -/
theorem doubleStop (k x : F) :
    k*(1-(2*x^2-1)) = 2*(k*(1-x))*(1+x) := by grind

/-- In the nonzero case the measured quotient returns the coefficient. -/
theorem amplitude (k x : F) :
    k*(4*(k*(1-x))-k*(1-(2*x^2-1))) = 2*(k*(1-x))^2 := by grind

/-- The two readings isolate the motion coefficient before choosing a speed. -/
theorem slope (m u x y : F) :
    (m^2+y*u^2)-(m^2+x*u^2) = (y-x)*u^2 := by grind

end ReciprocalSeam.LocalBalance
