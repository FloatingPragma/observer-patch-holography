import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamReturn

/-- One component of a tour. The applied spatial difference is minus
the centred second difference of the corresponding free record. -/
theorem composite (a b c d e p q r t : ℝ)
    (prev : p = 2*b - a - c)
    (mid : q = 2*c - b - d)
    (next : r = 2*d - c - e)
    (twice : t = 2*q - p - r) :
    81*t - 63*q = 81*(e - 4*d + 6*c - 4*b + a) + 63*(d - 2*c + b) := by
  rw [twice, prev, mid, next]
  ring

theorem advance (a b c d e z : ℝ)
    (reading : z = 81*(e - 4*d + 6*c - 4*b + a) + 63*(d - 2*c + b)) :
    e = 4*d - 6*c + 4*b - a + (z - 63*(d - 2*c + b))/81 := by
  linarith

theorem first (u g h loss z : ℝ)
    (reading : z = 81*h - 63*g - loss) :
    4*(u-3*g+h) - 6*(u-g) + 4*u - u +
      (z - 63*((u-3*g+h) - 2*(u-g) + u))/81 =
        u - 6*g + (5-7/9)*h - loss/81 := by
  rw [reading]
  ring

theorem integer_area (a w : ℝ) (alt : a = 1 ∨ 2 ≤ a)
    (law : 9*a*w = 1) (near : 1/18 < w) : a = 1 := by
  rcases alt with h | h
  · exact h
  · nlinarith

assert_no_sorry composite
assert_no_sorry advance
assert_no_sorry first
assert_no_sorry integer_area

end ReciprocalSeamV4.SeamReturn
