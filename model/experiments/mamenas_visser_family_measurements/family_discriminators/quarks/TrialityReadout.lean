import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.TrialityReadout

open scoped BigOperators ComplexConjugate

/-- With three unitary columns, the dark probability of a uniform-colour order
    interferometer controls the whole Frobenius distance to the phased identity. -/
theorem complete_dark (t : Fin 3 → Fin 3 → ℂ) (z : ℂ) (hz : Complex.normSq z = 1)
    (hu : (∑ i, ∑ j, Complex.normSq (t i j)) = 3) :
    (∑ i, ∑ j, Complex.normSq (t i j - (if i = j then z else 0))) =
      12 * ((1 - (∑ i, (t i i * conj z).re)/3)/2) := by
  simp [Fin.sum_univ_three, Complex.normSq_sub, hz] at hu ⊢
  linarith

/-- For a proper real rotation the normalized trace is (1+2 cos θ)/3.
    Either nontrivial cube-root reference leaves a large dark port. -/
theorem real_root_floor (c : ℝ) (hc : -1 ≤ c) :
    5/12 ≤ (1 + (1+2*c)/6)/2 := by linarith

/-- Tensor action multiplies the centre phases. A quark and a conjugate,
    and three fundamental legs, all have the unit phase. -/
theorem triality (w : ℂ) (hw : w^3 = 1) :
    w*w = w^2 ∧ w*w*w = 1 ∧ w*w^2 = 1 ∧ w^2*w^2 = w := by
  constructor
  · ring
  constructor
  · linear_combination hw
  constructor
  · linear_combination hw
  · linear_combination w*hw

/-- Common scalar phases on the two physical word factors go through both
    orders equally, leaving the complex order-path reading invariant. -/
theorem common_plate_phase (x y a b : ℂ)
    (ha : conj a * a = 1) (hb : conj b * b = 1) :
    conj (a*b*x) * (b*a*y) = conj x*y := by
  simp only [map_mul]
  calc
    _ = (conj a*a)*(conj b*b)*(conj x*y) := by ring
    _ = _ := by rw [ha,hb]; ring

end OPH.MamenasVisser.TrialityReadout

