import Std

/-! What a comparison of the two meters fixes. Statements about
    means take the error law and the chosen contacts as inputs. -/
namespace Spindle.Reunion.Rates

variable {K : Type} [Lean.Grind.CommRing K]

structure Pair (K : Type) (p q : K) [Lean.Grind.CommRing K] where
  xa : K
  xb : K
  ya : K
  yb : K
  gain : K
  first : xa = gain * p * ya
  second : xb = gain * q * yb

/-- A fixed gain can vary across contacts and either response can vanish. -/
theorem cancel (p q : K) (xs : List (Pair K p q)) :
    q * (xs.map (fun x => x.xa * x.yb)).sum =
    p * (xs.map (fun x => x.xb * x.ya)).sum := by
  induction xs with
  | nil => simp; grind
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, x.first, x.second]
    grind

/-- Changing the time unit on one arm alone is invisible if all three
    of its gains can change. Apply separately on each arm and contact. -/
theorem rescale (t g l h u v : K) (inverse : u*v = 1) :
    (u*t*(v*g), u*t*(v*l), u*t*(v*h)) = (t*g, t*l, t*h) := by
  simp only [Prod.mk.injEq]
  grind

/-- Coefficients recovered from a common turn and a stopped wait suffice
    to predict distinct turns r (quiet) and s (terminal). -/
theorem twoTurns (a b d e r s : K) :
    a + ((b+e)-e)*s + ((a+d)-a)*r + e*r*s =
    a + b*s + d*r + e*r*s := by grind

/-- One sign of the rejection margin for a product comparison.
    The price is included in the Gram coefficients A, B and C. -/
def excess (u v A B C x : Rat) : Rat :=
  (1-x)*u + x*v - (A*(1-x)^2 - 2*B*x*(1-x) + C*x^2)

/-- A positive margin at both ends excludes the entire cell, provided
    the Gram form is nonnegative in the sum direction. -/
theorem cell (u v A B C x y r : Rat) (h : 0 ≤ A+2*B+C)
    (lo : 0 ≤ r) (hi : r ≤ 1) (left : 0 < excess u v A B C x)
    (right : 0 < excess u v A B C y) :
    0 < excess u v A B C ((1-r)*x+r*y) := by
  have sq : 0 ≤ (x-y)*(x-y) := by
    by_cases k : 0 ≤ x-y
    · exact Rat.mul_nonneg k k
    · have := Rat.mul_nonneg (show 0 ≤ y-x by grind) (show 0 ≤ y-x by grind)
      grind
  have rest : 0 ≤ 1-r := by grind
  have diff := Rat.mul_nonneg (Rat.mul_nonneg lo rest) (Rat.mul_nonneg h sq)
  have chord : 0 < (1-r)*excess u v A B C x + r*excess u v A B C y := by
    have := Rat.mul_nonneg rest (Rat.le_of_lt left)
    by_cases k : r = 0
    · have h1 := Rat.mul_pos (show 0 < 1-r by grind) left
      have h2 := Rat.mul_nonneg lo (Rat.le_of_lt right)
      grind
    have := Rat.mul_pos (show 0 < r by grind) right
    grind
  unfold excess at chord ⊢
  grind

end Spindle.Reunion.Rates
