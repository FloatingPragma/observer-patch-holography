import Init

/-!
Scalar parts of the mobile-price proof. FIELD.md connects the first
three identities to the operator bounds. READOUT.md gives the register
assumptions, including where the controller changes the price.
-/

namespace ReciprocalSeam.Guide.Mobile
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Difference of squared spectral bounds for half a unit of hopping.
Here s is the overlap of the two one-mode vacua. -/
theorem projection (k s : F) :
    (1+k)^2 - (1+k^2+2*k*s) = 2*k*(1-s) := by grind

/-- Secant minus denominator for (1+k)(2+t²/(12k)), after
multiplication by 12 * a * b * k. Here a ≤ k ≤ b. -/
theorem secant (k a b t : F) :
    (a+b-k)*k*t^2 - a*b*t^2 = (k-a)*(b-k)*t^2 := by grind

/-- The nonnegative remainder in the positive-vector bound, after
multiplication by the two positive trial components. -/
theorem ratio (x y u v : F) :
    u*v*(x-y)^2 - v*(u-v)*x^2 - u*(v-u)*y^2 = (v*x-u*y)^2 := by grind

/-- If the lower endpoint a sets the controller, the compensated price
is the chosen common level plus the calibration error. -/
theorem compensation (v a level error : F) (receipt : v = a+error) :
    v+(level-a) = level+error := by grind

/-- The two equal-weight inverse factors for a perturbation with
opposite signs. The denominator is 1-u² after averaging. -/
theorem parity (u left right : F)
    (l : (1-u)*left = 1) (r : (1+u)*right = 1) :
    (1-u^2)*(left+right) = 2 := by
  have hl : (1-u^2)*left = 1+u := by
    calc
      _ = (1+u)*((1-u)*left) := by grind
      _ = _ := by rw [l]; grind
  have hr : (1-u^2)*right = 1-u := by
    calc
      _ = (1-u)*((1+u)*right) := by grind
      _ = _ := by rw [r]; grind
  grind

end

/-- Clear denominators in the spectral weight estimate. Preparing a
trial of mean at most e forces a response at credit h if the whole
spectrum lies above l. Here p of n units of weight can respond. -/
theorem credit (p n l h e : Int)
    (bound : l*p+h*(n-p) ≤ e*n) :
    (h-e)*n ≤ (h-l)*p := by grind

/-- Every new compensated debit and every other debit differ by no
more than the common receipt width, measured in fine bins. -/
theorem twoReceipts (v a w b width : Int)
    (one : a ≤ v) (two : v ≤ a+width)
    (three : b ≤ w) (four : w ≤ b+width) :
    -width ≤ (v-a)-(w-b) ∧ (v-a)-(w-b) ≤ width := by omega

end ReciprocalSeam.Guide.Mobile
