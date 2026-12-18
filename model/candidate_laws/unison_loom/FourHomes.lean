import Std

/-! A clock-free obstruction for four homes. Labels select events, never times.
Time and distance use a common unit. -/

namespace Loom.FourHomes
open Lean.Grind

variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- Two paths of three comparable pairs cross from the ends of a side.
Two paths of two incomparable pairs return to their starting homes.
Endpoint times cancel even with a separate clock at each home. -/
theorem cancel (a b c d e f g h u v s x y r : K)
    (ab : a + s - 2*r ≤ b) (bc : b + s - 2*r ≤ c) (cd : c + s - 2*r ≤ d)
    (ef : e + s - 2*r ≤ f) (fg : f + s - 2*r ≤ g) (gh : g + s - 2*r ≤ h)
    (au : u < a + x + 2*r) (uh : h < u + x + 2*r)
    (ev : v < e + y + 2*r) (vd : d < v + y + 2*r) :
    3*s < x + y + 10*r := by
  grind

omit [LE K] [LT K] [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [OrderedRing K] in
/-- The gap between four squared sides and two squared diagonals
in one coordinate. Sum over coordinates for Euclidean distance. -/
theorem coordinate (a b c d : K) :
    (a-b)^2 + (b-c)^2 + (c-d)^2 + (d-a)^2 -
      ((a-c)^2 + (b-d)^2) = (a-b+c-d)^2 := by
  grind

/-- For opposite homes, let a and b be their nonnegative endpoint
delays ordered a ≥ b. The two linear coefficients in the expanded
quadrilateral are u and v. The distance imbalance is at most q. -/
theorem opposite (q a b u v : K)
    (lo : 0 ≤ b) (hi : b ≤ a) (single : -q ≤ u) (pair : 0 ≤ u+v) :
    -(q*(a-b)) ≤ a*u+b*v := by
  have h₁ : 0 ≤ a-b := by grind
  have h₂ : 0 ≤ u+q := by grind
  have hp := OrderedRing.mul_nonneg h₁ h₂
  have hq := OrderedRing.mul_nonneg lo pair
  grind

/-- Adding a nonnegative length to each endpoint preserves the
squared quadrilateral inequality. Here p and r are the differences
of the endpoint lengths on each diagonal, and a and b their sums. -/
theorem delayed (q p r a b u v : K) (hp : 0 ≤ p) (hr : 0 ≤ r)
    (ha : p ≤ a) (hb : r ≤ b) (hu : -(q*p) ≤ u) (hv : -(q*r) ≤ v) :
    0 ≤ q^2 + p^2 + r^2 + 2*a*b + 2*(u+v) := by
  have h₁ : 0 ≤ a-p := by grind
  have h₂ : 0 ≤ b-r := by grind
  have h₃ : 0 ≤ b := by grind
  have h₄ := OrderedRing.mul_nonneg h₁ h₃
  have h₅ := OrderedRing.mul_nonneg hp h₂
  have h₆ := OrderedRing.sq_nonneg (a := q-p-r)
  grind

/-- For the longest side s the allowed error per comparison (2r)
must exceed 3.4% of s. This also covers position errors up to r. -/
theorem motion (s x y r : K) (hs : 0 ≤ s)
    (quad : x^2 + y^2 ≤ 4*s^2) (path : 3*s < x + y + 10*r) :
    17*s < 1000*r := by
  apply Classical.byContradiction
  intro h
  have pos : 0 < 100*(x+y) - 283*s := by grind
  have also : 0 < 100*(x+y) + 283*s := by grind
  have hp := OrderedRing.mul_pos pos also
  have hn := OrderedRing.sq_nonneg (a := x-y)
  have := OrderedRing.sq_nonneg (a := s)
  grind

end Loom.FourHomes
