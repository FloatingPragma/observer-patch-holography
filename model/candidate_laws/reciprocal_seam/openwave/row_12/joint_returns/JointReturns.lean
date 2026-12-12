import Std

namespace ReciprocalSeam.JointReturns

/-- For each unordered pair of letters, tracing the route and its reverse
contributes these two equal-word tests with opposite blade signs. -/
def pair (x y : Int) : Int :=
  (if 3*x = y then 1 else 0) - (if 3*x = -y then 1 else 0)

/-- Equal gaps on both observers cannot contribute at lap ratio 3 to 1. -/
theorem diagonal (x : Int) : pair x x = 0 := by
  unfold pair
  split <;> split <;> omega

/-- Multiply the sign product mean by 625. The blade differences summed
over the colour multiplicity are (4,1,1) and (-3,3,-2) in the order
colour-upper, colour-lower, lower-upper. Diagonal terms vanish above.
Use any common integer scale for the charges. -/
def numerator (c e : Int) : Int :=
  -24 * pair c (c+e) + 16 * pair c (-e)
  + 6 * pair (c+e) c + 4 * pair (c+e) (-e)
  + 6 * pair (-e) c - 6 * pair (-e) (c+e)

set_option maxHeartbeats 600000 in
theorem identify (c e : Int) (h : e > 0) :
    numerator c e = -16 ↔ 3*c = e := by
  unfold numerator pair
  repeat' first | omega | split

set_option maxHeartbeats 600000 in
theorem margin (c e : Int) (h : e > 0) (bad : 3*c ≠ e) :
    (numerator c e + 16).natAbs ≥ 8 := by
  unfold numerator pair
  repeat' first | omega | split

theorem common_offset (c u l r : Int) :
    numerator ((c+r)-(u+r)) ((u+r)-(l+r)) = numerator (c-u) (u-l) := by
  congr 1 <;> omega

/-- Upper must be calibrated zero against a vacancy for the absolute claim.
A two-colour group with an upper or lower then gives the signed fractions. -/
theorem groups (c u l : Int) (h : u > l) (zero : u = 0)
    (measured : numerator (c-u) (u-l) = -16) :
    3 * (2*c+u) = 2 * (u-l) ∧ 3 * (2*c+l) = -(u-l) ∧
    2*(2*c+u) + (2*c+l) = u-l ∧ (2*c+u) + 2*(2*c+l) = 0 := by
  have ratio := (identify (c-u) (u-l) (by omega)).mp measured
  omega

end ReciprocalSeam.JointReturns
#print axioms ReciprocalSeam.JointReturns.identify
#print axioms ReciprocalSeam.JointReturns.margin
#print axioms ReciprocalSeam.JointReturns.groups
