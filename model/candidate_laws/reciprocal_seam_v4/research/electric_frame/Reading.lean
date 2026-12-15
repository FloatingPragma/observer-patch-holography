import Init

/-!
Scalar checks for the electric comparison, the two phase readers and the
passive preparation. Matrix dimensions and error budgets are checked separately.
-/
namespace ReciprocalSeam.ElectricFrame
open Lean.Grind
variable {F : Type} [CommRing F]

/-- On a right eigenline, r is the return and t its inverse. Twice the
squared imaginary response is one minus the full-turn reading. -/
theorem parity (r t z i : F) (hr : r^2 = z) (ht : t^2 = z)
    (hi : i^2 = -1) (inv : r*t = 1) :
    (i*(t-r))^2 = 2*(1-z) := by
  calc
    _ = i^2*(t^2+r^2-2*(r*t)) := by grind
    _ = _ := by rw [hr, ht, hi, inv]; grind

/-- Eliminate a common arrival contribution in paired receiver banks. -/
theorem subtraction (background x a b : F) :
    ((background+x)*a - background*a) - ((background+x)*b-background*b) =
      x*(a-b) := by grind

/-- Every postselection loss is priced before taking the conditional mean. -/
theorem refused (p d g a b r q e : F)
    (h : d = d*(1-p)+e*q+r+g*(a-b)) : q*e = d*p+g*(b-a)-r := by grind

/-- The measured rail occupation and in-phase return fix the axial ratio. -/
theorem ratio (m b u : F) :
    b*(m*b*u^2) = m*(b*u)^2 := by grind

/-- Invert the two squared phase readings without a supplied speed or a store. -/
theorem recover (a b m s : F) (ha : a^2 = m^2+4*s) (hb : b^2 = m^2+16*s) :
    4*a^2-b^2 = 3*m^2 ∧ b^2-a^2 = 12*s := by
  rw [ha, hb]
  constructor <;> grind

/-- A common kick can raise a filled reference and lower the incremental bill. -/
theorem undo (m gap overlap wave : F) :
    (gap + 2*m*(1-overlap^2)*wave^2) - 2*m*(1-overlap^2)*wave^2 = gap := by
  grind

/-- Squared norm of the unnormalised positive eigenvector in each ramp block. -/
theorem norm (e m b : F) (h : e^2 = m^2+b^2) :
    (e+m)^2 + b^2 = 2*e*(e+m) := by grind

/-- The two half-swap quadratures and orthogonal return exhaust the input.
At c strictly between -1 and 1 the third term is positive over the reals. -/
theorem live_return (c : F) :
    (1+c)^2 + (1-c)^2 + 2*(1-c^2) = 4 := by grind

/-- In the plane of the launch and the refused direction, either sign of
the swap has equal disagreement rates on successive projections. -/
theorem flip_pair (c d : F) (unit : c^2 + d^2 = 1) :
    (1+c)^2 + d^2 = 2*(1+c) ∧ (1-c)^2 + d^2 = 2*(1-c) := by
  constructor <;> grind

/-- A partial return at one visit gives a nonzero second clock component.
Here s and b are the sine and cosine of the exchange angle. -/
theorem two_lines (s b c : F) (unit : s^2+b^2 = 1) :
    (1-(s*c)^2) - b^2 = s^2*(1-c^2) := by grind

end ReciprocalSeam.ElectricFrame
