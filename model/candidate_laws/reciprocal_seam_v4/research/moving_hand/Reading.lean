import Init

/-!
Scalar parts of the charged hand calculation. The detector, the measured
inequalities and the finite spectrum of the bearing operator are inputs.
-/
namespace ReciprocalSeam.MovingHand
open Lean.Grind
variable {F : Type} [CommRing F]

/-- On the orbit of a returned vector with compression x and orthogonal
component s, the two reflections give a norm preserving rotation. -/
theorem rotation (a b x s : F) (unit : x^2+s^2 = 1) :
    (x*a+s*b)^2 + (x*b-s*a)^2 = a^2+b^2 := by
  calc
    _ = (x^2+s^2)*(a^2+b^2) := by grind
    _ = _ := by rw [unit]; grind

/-- The hands on a pair have opposite phase factors u and v. -/
theorem handPair (c u v : F) (mixer : c^2 = 2) (unit : u*v = 1) :
    (c+u)*(c+v) = 3+c*(u+v) := by grind

/-- Rationalize the work above the paid reference. -/
theorem work (g c w z : F) (square : w^2 = (1+c)^2-z) :
    (g*(1+c-w))*(1+c+w) = g*z := by grind

/-- If d is the clock shift and d = slope times squared chord,
the hypothesized speed squared multiplies that same chord. -/
theorem chord (m d slope u : F) (measured : d = slope*u) :
    (m+d)^2-m^2 = slope*(2*m+d)*u := by rw [measured]; grind

/-- Increasing positive shifts and slopes contradict a common speed
at every nonnegative rest offset. -/
theorem separated [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F]
    [OrderedRing F] (m a b s t : F) (rest : 0 ≤ m)
    (pa : 0 < a) (ps : 0 < s) (ab : a < b) (st : s < t) :
    s*(2*m+a) < t*(2*m+b) := by
  have left := OrderedRing.mul_lt_mul_of_pos_left
    (show 2*m+a < 2*m+b by grind) ps
  have right := OrderedRing.mul_lt_mul_of_pos_right st
    (show 0 < 2*m+b by grind)
  grind

end ReciprocalSeam.MovingHand
