import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace FourStations

/-- Consequences of the six time boxes at absolute tolerance 1/1000.
    x,y are BP,CP, c is BC and z is AP. -/
theorem timing {x y c z ab ac a b d p : ℝ}
    (pa : 0 ≤ a) (pb : 0 ≤ b) (pd : 0 ≤ d) (pp : 0 ≤ p)
    (bc : c ≤ x+y) (az : z ≤ ab+x) (bz : z ≤ ac+y)
    (hp : 1999/1000 ≤ z+a+p)
    (ha : ab+a+b ≤ 2001/1000) (hb : ac+a+d ≤ 2001/1000)
    (hX : x+b+p ≤ 1001/1000)
    (hY : y+d+p ≤ 1001/1000)
    (hc : 1999/1000 ≤ c+b+d) :
    496/1000 ≤ x ∧ 496/1000 ≤ y ∧ x+y-c ≤ 3/1000 ∧
    x+y+c ≤ 4004/1000 ∧ 2001/1000-a ≤ z+35/10000 ∧
    2001/1000-a ≤ 2001/1000 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- The squared-distance comparison at the division point of BC
    predicts incompatible bounds on the range to A. -/
theorem impossible {x y c z L u v : ℝ}
    (hx : 496/1000 ≤ x) (hy : 496/1000 ≤ y)
    (hc : 0 ≤ x+y-c) (hd : x+y-c ≤ 3/1000)
    (he : x+y+c ≤ 4004/1000) (hl : L ≤ z+35/10000)
    (hu : L ≤ 2001/1000) (hL : 0 ≤ L) (hv : 0 ≤ v)
    (triangle : z ≤ u+v)
    (first : 4*u^2 ≤ (x+y-c)*(x+y+c))
    (second : L^2-v^2 ≥ x*y - (x+y-c)*(x+y+c)/4) : False := by
  have gap : (x+y-c)*(x+y+c) ≤ 12012/1000000 := by
    nlinarith [mul_le_mul_of_nonneg_left he hc]
  have small : u < 55/1000 := by nlinarith
  have dist : L^2-v^2 ≥ 243013/1000000 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]
  have vle : v ≤ L := by nlinarith
  have tight : L-v ≤ 585/10000 := by linarith
  have a := mul_le_mul_of_nonneg_right tight (add_nonneg hL hv)
  nlinarith

assert_no_sorry timing
assert_no_sorry impossible
end FourStations
