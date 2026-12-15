import Init

/-!
Scalar identities for the tree readings in README.md.
The carrier, joint exchanges and held charges are supplied.
-/
namespace ReciprocalSeam.BalancedTip

def bill (a b c d : Int) := a^2+b^2+c^2+d^2

/-- Only the arrivals at T, Q and S change the gap. -/
theorem ends (t q r s : Int) :
    bill (t+q+r+s+3) (q+r+s) (r+s-3) s -
    bill (t+q+r+s) (q+r+s) (r+s) (s+3) = 9+6*(t+q-s) := by
  unfold bill
  grind

/-- The common work of a bias change at R includes all three traversed links. -/
theorem common (x y n : Int) :
    bill (y+3*n) y (y-3*n) (3-3*n) - bill (x+3*n) x (x-3*n) (3-3*n) =
    3*(y^2-x^2) := by
  unfold bill
  grind

/-- An additional single odd write cannot leave an odd price. -/
theorem parity (a b k : Int) :
    (a+3)^2-a^2 + ((b+(2*k+1))^2-b^2) =
    2*(3*a+b+2*b*k+2*k^2+2*k+5) := by grind

theorem two_links (a b k : Int) :
    (a+3)^2-a^2 + ((b+(2*k+1))^2-b^2) ≠ 9 := by
  rw [parity]
  omega

/-- A positive colour crossing into the weighing region. -/
theorem probe (f : Int) :
    2^2+(-f-1)^2+1 - (3^2+f^2) = 2*f-3 := by grind

/-- Subtracting the blank removes the two end fields of the probe. -/
theorem differential (a b : Int) :
    (2*b-3)-(2*a-3) = 2*(b-a) := by grind

end ReciprocalSeam.BalancedTip
