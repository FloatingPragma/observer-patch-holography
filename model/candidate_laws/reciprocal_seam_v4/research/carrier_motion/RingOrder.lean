import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

/-! Six stationary receivers. Units set the limiting speed to one.
All assigned times are arbitrary. Causal relations must be reflected. -/
namespace ReciprocalSeamV4.RingOrder

/-- A0 to N1 to A2 to N3 to A4 traverses the same side four times.
X2, opposite A, is unrelated both to A0 and to A4. -/
theorem opposite (t u v w y x s d : ℝ)
    (h1 : t+s ≤ u) (h2 : u+s ≤ v) (h3 : v+s ≤ w) (h4 : w+s ≤ y)
    (i : x-t < d) (j : y-x < d) : 2*s < d := by
  linarith

theorem squares (s d : ℝ) (hs : 0 ≤ s) (he : 2*s < d) : 4*s^2 < d^2 := by
  nlinarith

def sides (a b c d e f : ℝ) : ℝ :=
  (a-b)^2+(b-c)^2+(c-d)^2+(d-e)^2+(e-f)^2+(f-a)^2
def diagonals (a b c d e f : ℝ) : ℝ :=
  (a-d)^2+(b-e)^2+(c-f)^2

theorem coordinate (a b c d e f : ℝ) :
    diagonals a b c d e f ≤ 2*sides a b c d e f := by
  have h :
      2*sides a b c d e f - diagonals a b c d e f =
      ((a+d)-(b+e))^2 + ((b+e)-(c+f))^2 + ((c+f)-(a+d))^2 +
      ((a-d)-(b-e)+(c-f))^2 := by
    unfold sides diagonals
    ring
  exact sub_nonneg.mp (h.symm ▸ by positivity)

/-- Sum per-coordinate estimates in arbitrary finite dimension. -/
theorem euclidean (n : ℕ) (a b c d e f : Fin n → ℝ) :
    (∑ i, diagonals (a i) (b i) (c i) (d i) (e i) (f i)) ≤
    2 * (∑ i, sides (a i) (b i) (c i) (d i) (e i) (f i)) := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i _ => coordinate _ _ _ _ _ _)

/-- Arguments are the squared lengths. Each opposite distance occurs
twice when the chronological inequality is taken at all six corners. -/
theorem noStationary (a b c d e f x y z : ℝ)
    (geo : x+y+z ≤ 2*(a+b+c+d+e+f))
    (ax : 4*a<x) (byy : 4*b<y) (cz : 4*c<z)
    (dx : 4*d<x) (ey : 4*e<y) (fz : 4*f<z) : False := by
  linarith

/-- In the normalized changing-scale fit, a lower bound on one leg
is the positive root minus the ratio. Compare squares without roots. -/
theorem rootBound (q x a z : ℝ) (hz : 0 ≤ z)
    (h : z^2 = x^2+1-2*q*x) (s : (x+a)^2 ≤ x^2+1-2*q*x) :
    a ≤ z-x := by nlinarith

/-- Combining any two consecutive contact lower bounds with the
strict upper bound from the opposite pair cancels the middle scale. -/
theorem ratio (a b s t r u v : ℝ) (ht : 0<t)
    (l : s+t*a ≤ u) (m : r+t*b ≤ v) (o : u+v < s+r) : a+b<0 := by
  by_contra! h
  nlinarith [mul_nonneg ht.le h]

assert_no_sorry opposite
assert_no_sorry squares
assert_no_sorry coordinate
assert_no_sorry euclidean
assert_no_sorry noStationary
assert_no_sorry rootBound
assert_no_sorry ratio
end ReciprocalSeamV4.RingOrder
