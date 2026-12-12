import Std

set_option autoImplicit false
namespace ReciprocalSeam.SharpFloor

/- Raw charges are in thirds. Every seam reading has been multiplied by
the same positive denominator d. The statements use only scalar readings.
The chart supplies the indicated cut sums and incident lists. -/

def sq : List Int → Int
  | [] => 0
  | x :: tail => x*x + sq tail

private theorem square (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h' : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h' h'

theorem complete (d : Int) (xs : List Int) :
    sq (xs.map (· - d)) = sq xs - 2*d*xs.sum + xs.length*d*d := by
  induction xs with
  | nil => simp [sq]
  | cons x xs ih =>
    simp only [List.map_cons, sq, List.sum_cons, List.length_cons, Int.natCast_succ]
    grind

/-- List the seams entering the two lower sites from outside their union.
Internal seams are in other. Adding the gradient of the lower indicator
subtracts d on each listed inward reading. -/
theorem residual {d : Int} {lower other : List Int}
    (charge : lower.sum = 6*d) (degree : (lower.length : Int) ≤ 6) :
    sq (lower.map (· - d)) + sq other + 6*(d*d) ≤ sq lower + sq other := by
  rw [complete, charge]
  have h := Int.mul_nonneg (show 0 ≤ 6 - (lower.length : Int) by omega) (square d)
  grind

/-- Take the component of the +2 triple. It contains n of the two
negative triples, hence n < 2 for a proper split. On its outward cut,
the lower indicator on each exterior endpoint is zero. The correction k
counts cut edges from a lower in the component and can be positive.
The residual divergences are integral before multiplying by d. -/
theorem cut {n k : Int} {vertices : List Int}
    (proper : n < 2) (exterior : 0 ≤ k)
    (total : vertices.sum = 2 - n + k) :
    ∃ z ∈ vertices, 1 ≤ z := by
  have positive : 0 < vertices.sum := by omega
  clear total
  induction vertices with
  | nil => simp at positive
  | cons x xs ih =>
    rw [List.sum_cons] at positive
    by_cases h : 1 ≤ x
    · exact ⟨x, by simp, h⟩
    · obtain ⟨z, mem, hz⟩ := ih (by omega)
      exact ⟨z, by simp [mem], hz⟩

private theorem three (a b c : Int) :
    (a+b+c)*(a+b+c) ≤ 3*(a*a+b*b+c*c) := by
  have h := square (a-b)
  have i := square (b-c)
  have j := square (c-a)
  grind

private theorem scaled {d z : Int} (pos : 0 < d) (hz : 1 ≤ z) : d ≤ d*z := by
  have h := Int.mul_nonneg (show 0 ≤ d by omega) (show 0 ≤ z-1 by omega)
  grind

private theorem monotone {d x : Int} (pos : 0 < d) (h : d ≤ x) : d*d ≤ x*x := by
  have hx := Int.mul_nonneg (show 0 ≤ x-d by omega) (show 0 ≤ x+d by omega)
  grind

/-- Supply the three outward residual readings at each owner of the
component, padded with zero. They occur once in the total R.
W = (sq lower + sq other)/(18*d²), so W ≥ 19/54. -/
theorem gap {d n k R : Int} {lower other vertices : List Int}
    (pos : 0 < d) (charge : lower.sum = 6*d) (degree : (lower.length : Int) ≤ 6)
    (proper : n < 2) (exterior : 0 ≤ k) (total : vertices.sum = 2 - n + k)
    (record : R = sq (lower.map (· - d)) + sq other)
    (pins : ∀ z ∈ vertices, ∃ a b c : Int, a+b+c = d*z ∧ a*a+b*b+c*c ≤ R) :
    19*(d*d) ≤ 3*(sq lower + sq other) := by
  obtain ⟨z, mem, hz⟩ := cut proper exterior total
  obtain ⟨a, b, c, sum, cost⟩ := pins z mem
  have h := monotone pos (scaled pos hz)
  have t := three a b c
  rw [sum] at t
  have e := residual (other := other) charge degree
  omega

/-- Charge half the cost of a possible shared seam t to this endpoint. -/
private theorem halfCost {d a b t : Int} (pos : 0 < d) (h : d ≤ a+b+t) :
    d*d ≤ 4*(a*a+b*b) + 2*(t*t) := by
  have u := square (4*a-d)
  have v := square (4*b-d)
  have w := square (2*t-d)
  have r := Int.mul_nonneg (show 0 ≤ d by omega) (show 0 ≤ a+b+t-d by omega)
  grind

/-- Stronger on a simple graph. The outside list uses inward divergences,
so the two lists have equal sums by cancellation. At the chosen pair of
vertices put the shared seam, if present, last (t and u). Otherwise any
order works. All unshared pins are distinct, hence charging half of each
last pin counts no seam twice. This yields W ≥ 13/36. -/
theorem twoOwners {d n k R : Int} {lower other inside outside : List Int}
    (pos : 0 < d) (charge : lower.sum = 6*d) (degree : (lower.length : Int) ≤ 6)
    (proper : n < 2) (exterior : 0 ≤ k) (total : inside.sum = 2 - n + k)
    (balance : outside.sum = inside.sum)
    (record : R = sq (lower.map (· - d)) + sq other)
    (pins : ∀ z ∈ inside, ∀ w ∈ outside, ∃ a b t c e u : Int,
      a+b+t = d*z ∧ c+e+u = d*w ∧
      2*(a*a+b*b+c*c+e*e) + t*t + u*u ≤ 2*R) :
    13*(d*d) ≤ 2*(sq lower + sq other) := by
  obtain ⟨z, iz, hz⟩ := cut proper exterior total
  obtain ⟨w, ow, hw⟩ := cut proper exterior (balance.trans total)
  obtain ⟨a, b, t, c, e, u, first, second, cost⟩ := pins z iz w ow
  have x := halfCost pos (show d ≤ a+b+t by rw [first]; exact scaled pos hz)
  have y := halfCost pos (show d ≤ c+e+u by rw [second]; exact scaled pos hw)
  have h := residual (other := other) charge degree
  omega

end ReciprocalSeam.SharpFloor
