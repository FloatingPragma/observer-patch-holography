import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

/-!
Local algebra for the zero-detuning alternating path comparison.
All turn formulas clear the factor two in normalized conjugation.
The incidence sum assumes that each adjacent pair is counted once.
-/

namespace ReciprocalSeamV4.Invariant

variable {R : Type*} [Ring R]

/-- Conjugating the two inverse turns by the layer yields the two forward
turns in reverse order. Pad either missing neighbour with t = T = 1 or
u = U = 1. Distant commuting gates have already been removed. -/
theorem neighbours (t T u U x : R) (ht : t*T = 1) (hu : u*U = 1)
    (far : t*u = u*t) (back : U*T = T*U) :
    t*u * (T*x*t + U*x*u) * (U*T) = u*x*U + t*x*T := by
  rw [mul_add, add_mul]
  congr 1
  · rw [far, back, ← mul_assoc, ← mul_assoc, ← mul_assoc,
      mul_assoc u t T, ht, mul_one, mul_assoc _ t _, ht, mul_one]
  · rw [← mul_assoc, ← mul_assoc, ← mul_assoc, mul_assoc t u U, hu,
      mul_one, mul_assoc _ u _, hu, mul_one]

section Turns

variable (i : R) (ii : i*i = -1) (central : ∀ x, i*x = x*i)
include ii central

private theorem expand (x y : R) :
    (1+i*x)*y*(1-i*x) = y + x*y*x + i*(x*y-y*x) := by
  have sand : i*x*y*(i*x) = -(x*y*x) := by
    rw [← mul_assoc, ← central (i*x*y)]
    simp only [← mul_assoc, ii, neg_mul, one_mul]
  calc
    _ = y - i*x*y*(i*x) + (i*x*y-y*i*x) := by noncomm_ring
    _ = _ := by rw [sand, ← central y]; noncomm_ring

/-- Adjacent swaps on the equal-price sector. -/
theorem turn (a b : R) (aa : a*a = 1) (bb : b*b = 1)
    (braid : a*b*a = b*a*b) :
    (1+i*a)*(1-b)*(1-i*a) =
    (1-i*b)*(1-a)*(1+i*b) + (a-b) := by
  have rev := expand (-i) (by simpa using ii)
    (fun y => by rw [neg_mul, mul_neg, central y]) b (1-a)
  rw [neg_mul, ← sub_eq_add_neg, sub_neg_eq_add] at rev
  rw [expand i ii central, rev]
  noncomm_ring [braid, aa, bb]

/-- Boundary accounting for twice the price. Start with four copies of
every X = 1 − S. Each incidence removes one active and two inactive
copies, and adds a doubled conjugate. Both sides share the same base
after using neighbours to write the left side with forward turns. -/
theorem incidences {ι : Type*} (edges : Finset ι) (a b : ι → R)
    (aa : ∀ j ∈ edges, a j*a j = 1)
    (bb : ∀ j ∈ edges, b j*b j = 1)
    (braid : ∀ j ∈ edges, a j*b j*a j = b j*a j*b j) :
    ∑ j ∈ edges, ((1+i*a j)*(1-b j)*(1-i*a j) - (1-a j) - 2*(1-b j)) =
    ∑ j ∈ edges, ((1-i*b j)*(1-a j)*(1+i*b j) - (1-b j) - 2*(1-a j)) := by
  refine Finset.sum_congr rfl ?_
  intro j hj
  rw [turn i ii central _ _ (aa j hj) (bb j hj) (braid j hj)]
  noncomm_ring

end Turns

/-- An earlier adjacent contact at height h precedes the next height
and they alternate strictly. This checks the local event order. -/
theorem adjacentOrder (h : ℤ) (m : ℕ) :
    2*(m : ℤ) + h < 2*(m : ℤ) + (h+1) ∧
    2*(m : ℤ) + (h+1) < 2*((m : ℤ)+1) + h := by
  omega

/-- After a complete sweep, every contact in the prefix is shifted
by two labels. All initial contacts lie strictly below L + 2. -/
theorem prefixLabels (h L : ℤ) (hL : h ≤ L) (m : ℕ) :
    h < L+2 ∧ (2*((m : ℤ)+1)+h < L+2 ↔ 2*(m : ℤ)+h < L) := by
  omega

/-- Transfer a commuting operator q to the original sweep U by an
invertible prefix D. The schedule identity itself is a hypothesis. -/
theorem transport (D d U V q : R) (left : d*D = 1) (right : D*d = 1)
    (schedule : D*U = V*D) (stable : q*V = V*q) :
    (d*q*D)*U = U*(d*q*D) := by
  have inverse : d*V = U*d := by
    calc
      _ = d*(V*D)*d := by rw [← mul_assoc, mul_assoc _ D d, right, mul_one]
      _ = _ := by rw [← schedule, ← mul_assoc, left, one_mul]
  rw [mul_assoc (d*q) D U, schedule, mul_assoc, ← mul_assoc q, stable,
      ← mul_assoc, ← mul_assoc, inverse, mul_assoc U d q, mul_assoc U (d*q) D]

assert_no_sorry adjacentOrder
assert_no_sorry prefixLabels
assert_no_sorry transport
assert_no_sorry neighbours
assert_no_sorry turn
assert_no_sorry incidences

end ReciprocalSeamV4.Invariant
