import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith

/-! Balanced four-observer sources. The six weights correspond to plus
at AB, AC, AD, BC, BD and CD respectively. -/

namespace OPH.StarPrice

/-- Six weights with identical individual sign frequencies are three
pairs, even when no reversal symmetry is imposed on the joint law. -/
theorem reverse_weights (a b c d e f : ℝ)
    (one : a+b+c = 1/2) (two : a+d+e = 1/2)
    (three : b+d+f = 1/2) (four : c+e+f = 1/2) :
    a = f ∧ b = e ∧ c = d ∧ 2*(a+b+c) = 1 := by
  constructor
  · linarith
  constructor
  · linarith
  exact ⟨by linarith, by linarith⟩

/-- The equal signs have one joint completion. Unequal signs have two.
The receiver tosses a fair coin on an ordinary tie. -/
theorem error_price (same different : ℝ) (norm : same + different = 0) :
    -(same * Real.log (1/6) + different * Real.log (2/6)) =
      -2 * Real.log 2 * (different / 2) ∧
    6 * same = -12 * (different / 2) := by
  rw [Real.log_div (by norm_num : (1 : ℝ) ≠ 0) (by norm_num : (6 : ℝ) ≠ 0),
      Real.log_one, Real.log_div (by norm_num : (2 : ℝ) ≠ 0) (by norm_num : (6 : ℝ) ≠ 0)]
  constructor
  · linear_combination Real.log 6 * norm
  · linarith

/-- The mean of any detector on the six signs from two error rates.
x,y,z are the three agreement probabilities, A,B,C the means on
the associated pair of reversed reports. -/
theorem two_decoders (x y z A B C eAB eAC : ℝ)
    (total : x+y+z = 1) (first : eAB = (y+z)/2) (second : eAC = (x+z)/2) :
    x*A+y*B+z*C = C+(A-C)*(1-2*eAB)+(B-C)*(1-2*eAC) := by
  linear_combination (A+B-C) * total + 2*(A-C)*first + 2*(B-C)*second

/-- When both ways of placing the unlike signs give smaller readings,
the comparison survives every convex mixture of those placements. -/
theorem robust_sign (a b c p : ℝ) (ab : b < a) (ac : c < a)
    (lo : 0 ≤ p) (hi : p ≤ 1) : p*b+(1-p)*c < a := by
  rcases eq_or_lt_of_le lo with h|h
  · subst p
    simpa using ac
  have pos := mul_pos h (sub_pos.mpr ab)
  have weak := mul_nonneg (sub_nonneg.mpr hi) (sub_nonneg.mpr ac.le)
  linarith

/-- Distinct crossed placements can produce a signal at fixed near
information. One receiver alone is then insufficient. -/
theorem hidden_placement (x y z t a b c : ℝ) :
    x*a + (y+t)*b + (z-t)*c - (x*a+y*b+z*c) = t*(b-c) := by ring

/-- Unit flow on the three tips differs from three central units by
the Laplacian of a single-site record. Subtracting its indicator
changes no difference between two other sites. -/
theorem tip_equivalence (dec : ℝ → ℝ) (atHub a b c : ℝ)
    (hub : dec atHub = atHub - 1)
    (one : dec a = a) (two : dec b = b) (three : dec c = c) :
    (dec atHub-dec a)+(dec atHub-dec b)+(dec atHub-dec c) =
      (atHub-a)+(atHub-b)+(atHub-c)-3 ∧ dec a - dec b = a-b := by
  rw [hub, one, two, three]
  exact ⟨by ring, rfl⟩

/-- The four sharp internal placements have electric tip charges
(1,1,1) or a permutation of (−3,1,1). In a harmonic exterior the
first has zero interaction and the next has this price. -/
theorem star_work (x y z rate : ℝ) (harmonic : x+y+z=0) :
    2*rate*(-x-y-z)=0 ∧ 2*rate*(3*x-y-z)=8*rate*x := by
  constructor <;> linear_combination -2*rate*harmonic

/-- Characteristic determinant in the two-dimensional subspace
orthogonal to the symmetric tip. Use the unnormalised basis
(1,-1,0),(1,1,-2) with squared norms 2 and 6. -/
theorem angular_det (x y z d : ℝ) (harmonic : x+y+z=0) :
    (x+y-2*d)*(x+y+4*z-6*d) - (x-y)^2 =
      12*(d^2 - (x^2+y^2+z^2)/6) := by
  rw [show z = -x-y by linarith]
  ring

/-- The two line shifts have equal magnitude. A receiver with the
lower branch more often than the upper reads an attractive splitting
only to the extent of that imbalance. -/
theorem selection (p gain : ℝ) :
    p*(-gain)+(1-p)*gain = -(2*p-1)*gain := by ring

/-- For a detector whose excess preference is bounded by K times
the splitting, a linear work tail is lost. -/
theorem finite_resolution (p gain K : ℝ) (hg : 0 ≤ gain)
    (h : |2*p-1| ≤ K*gain) :
    |p*(-gain)+(1-p)*gain| ≤ K*gain^2 := by
  rw [selection, abs_mul, abs_neg, abs_of_nonneg hg, sq, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right h hg

#print axioms reverse_weights
#print axioms error_price
#print axioms two_decoders
#print axioms robust_sign
#print axioms hidden_placement
#print axioms tip_equivalence
#print axioms star_work
#print axioms angular_det
#print axioms selection
#print axioms finite_resolution

end OPH.StarPrice
