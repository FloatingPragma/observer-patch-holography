import Init

/-!
Scalar parts of the fixed fork. The exchange, detector and error
arguments are in TREE.md and DETECTOR.md.
-/
namespace ReciprocalSeam.FixedFork
open Lean.Grind

def bill (a : Int) := (a+3)*(a+3)-a*a

theorem balanced (a b : Int) (sum : a+b = -3)
    (left : a ≤ b) (near : b ≤ a+1) :
    a = -2 ∧ b = -1 ∧ bill a = -3 ∧ bill b = 3 := by
  have ha : a = -2 := by omega
  have hb : b = -1 := by omega
  rw [ha,hb]
  decide

theorem source (a : Int) : bill a + bill (-3-a) = 0 := by
  unfold bill
  grind

theorem trunk (a b : Int) (ha : a = 0 ∨ a = 1) (hb : b = 0 ∨ b = 1) :
    (3*(a+b-1))*(3*(a+b-1)) + 9*(a+b-2*a*b) = 9 := by
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;> decide

theorem feed (running surplus : Int) :
    -3*(running+surplus) + 3*running + 3*surplus = 0 := by omega

variable {F : Type} [CommRing F]

theorem residual (j g x m : F) (h : j-g+x = m) (k : x = m) :
    j = g := by grind

theorem holding (j g u m : F) :
    (j+u-(g-m)) + (j-u-(g-m)) - 2*m = 2*(j-g) := by grind

theorem determinant (e m s : F) :
    (-m-e)*(m-e)-s*s = e*e-(m*m+s*s) := by grind

theorem sign (x y c : F) :
    (2*x*x)*((c+y)*(c+y)) - (2*x*x)*((c-y)*(c-y)) =
      (2*(2*x*c))*(2*x*y) := by grind

theorem reading (d g x y : F) (h : d*x = g*y) :
    2*d*(x*x) = g*(2*x*y) := by grind

theorem neutral (p q : F) :
    (1-p)*(1-q)+(1-p)*q+p*(1-q)+p*q = 1 := by grind

theorem work (a b p q e x y g : F)
    (h : (a-e)*p = g*x) (k : (b-e)*q = g*y) :
    a*p + b*q - e*(p+q) - g*(x+y) = 0 := by grind

end ReciprocalSeam.FixedFork
