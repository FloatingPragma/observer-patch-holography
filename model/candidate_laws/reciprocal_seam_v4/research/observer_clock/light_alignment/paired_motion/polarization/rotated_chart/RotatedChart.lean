import Init

/-!
Scalar algebra of the reorientation argument.
The locality class, chart and occupied interpretation are in README.md.
-/
namespace ReciprocalSeam.RotatedChart
open Lean.Grind
variable {F : Type} [CommRing F]

-- Add the equations for opposite directed moves.
theorem tie (a b p q : F)
    (h : a+p = b+q) (k : a-p = b-q)
    (cancel : ∀ x y : F, x+x = y+y → x = y) : a = b := by
  apply cancel
  grind

-- Off-diagonals of a matrix commuting with Z vanish.
-- Commutation with X equates its two diagonal entries.
theorem scalar (a b c d : F) (z₁ : b = -b) (z₂ : c = -c) (x : a = d)
    (cancel : ∀ x : F, x+x = 0 → x = 0) : b = 0 ∧ c = 0 ∧ a = d := by
  have hb : b+b = 0 := by grind
  have hc : c+c = 0 := by grind
  exact ⟨cancel _ hb, cancel _ hc, x⟩

theorem phases (a b x y : F) (h : x = -y) :
    a*b*x = -(b*a*y) := by grind

-- The relative determinant is unchanged on each full doublet.
theorem doublet (a b c d u v w z : F)
    (ha : a = -u) (hb : b = -v) (hc : c = -w) (hd : d = -z) :
    a*d-b*c = u*z-v*w := by grind

-- A scalar and a vector response separate with the two signs.
theorem cross (a b : F) :
    (a+b)*(a+b) - (a-b)*(a-b) = 4*a*b := by grind

end ReciprocalSeam.RotatedChart
