import Std

/-! Four pulse stations. The integer weights in front_length.py
check the linear inequalities before this argument. -/
namespace Spindle.Front

open Lean.Grind
variable {F : Type} [CommRing F]

/-- At each coordinate the excess of squared sides over squared
diagonals is a square. Sum over coordinates for Euclidean distances. -/
theorem coordinate (a b c d : F) :
    (a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2-((a-b)^2+(c-d)^2) =
    (a+b-c-d)^2 := by grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- Neither the speed nor the choice of distance unit enters the test. -/
theorem four_points (s p q x y z w : F)
    (pos : 0 < s) (scale : p+q = 16*s)
    (a : 20*s ≤ 10*x) (b : 10*x ≤ 53*s)
    (c : 35*s ≤ 10*y) (d : 10*y ≤ 66*s)
    (e : 40*s ≤ 10*z) (f : 10*z ≤ 82*s)
    (g : 22*s ≤ 10*w) (h : 10*w ≤ 62*s)
    (total : 73*x+101*y+122*z+84*w ≤ 2071*s)
    (flat : p*p+q*q ≤ x*x+y*y+z*z+w*w) : False := by
  have one : 0 ≤ (10*x-20*s)*(53*s-10*x) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have two : 0 ≤ (10*y-35*s)*(66*s-10*y) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have three : 0 ≤ (10*z-40*s)*(82*s-10*z) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have four : 0 ≤ (10*w-22*s)*(62*s-10*w) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have limit : 0 ≤ (2071*s-(73*x+101*y+122*z+84*w))*s :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have same : (p+q)*(p+q) = (16*s)*(16*s) := by rw [scale]
  have gap : 0 ≤ (p-q)*(p-q) := by
    by_cases h : p ≤ q
    · have h' : 0 ≤ (q-p)*(q-p) := OrderedRing.mul_nonneg (by grind) (by grind)
      grind
    · exact OrderedRing.mul_nonneg (by grind) (by grind)
  have strict := OrderedRing.mul_pos pos pos
  grind

end Spindle.Front
