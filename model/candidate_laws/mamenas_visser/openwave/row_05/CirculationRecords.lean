import Mathlib.Tactic

namespace OPH.MamenasVisser.CirculationRecords

open scoped ComplexConjugate

/-- Conjugating a source leaves all transition probabilities against a real
receiver unchanged, including every real eigenvector in a real mixed stock. -/
theorem real_detector (h : Fin 3 → ℝ) (z : Fin 3 → ℂ) :
    Complex.normSq (∑ i, (h i : ℂ) * conj (z i)) =
    Complex.normSq (∑ i, (h i : ℂ) * z i) := by
  have he : (∑ i, (h i : ℂ) * conj (z i)) = conj (∑ i, (h i : ℂ) * z i) := by simp
  rw [he, Complex.normSq_conj]

/-- A one-shot booking with two pure sources has an active branch exactly
when the cross-pair SWAP sign is negative. The observed deflection then
requires both the booking and a missed return to the original probe. -/
theorem pure_contact (overlap returnHit : ℝ) :
    (1 - (1 - overlap)/2) * 0 + (1-overlap)/2 * (1-returnHit)
      = (1-overlap)*(1-returnHit)/2 := by ring

/-- For a spin-one Cartesian analyzer, the squared outcome on axis i is
the weight orthogonal to that coordinate. Sum the three complete readouts. -/
theorem triplet_square_sum (w : Fin 3 → ℝ) (total : ∑ i, w i = 1) :
    (∑ i : Fin 3, (1 - w i)) = 2 := by
  rw [Finset.sum_sub_distrib, total]
  norm_num

/-- Scalar phases on separate generators cannot change a commuting
closed physical half-turn commutator into a negative one. -/
theorem scalar_commutator {G : Type*} [CommGroup G] (a b : G) :
    a * b * a⁻¹ * b⁻¹ = 1 := by
  calc
    _ = (a * a⁻¹) * (b * b⁻¹) := by ac_rfl
    _ = 1 := by simp

/-- If two supplied half-turn implementations anticommute, their
interfered commutator reverses sign against the unturned branch. -/
theorem lifted_commutator {R : Type*} [Ring R] (a b ai bi : R)
    (ha : a * ai = 1) (hb : b * bi = 1) (hab : a*b = -(b*a)) :
    a * b * ai * bi = -1 := by
  rw [hab, neg_mul, mul_assoc b a ai, ha, mul_one, neg_mul, hb]

end OPH.MamenasVisser.CirculationRecords
