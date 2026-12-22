import Mathlib.Tactic

namespace OPH.MamenasVisser.BondRecords

/-- The two phase sums in the three quadratic Fourier bases select precisely
the two orderings of an unordered pair. Arithmetic is in the field with three elements. -/
theorem four_basis_selection :
    ∀ i j k l : Fin 3, (i + j = k + l ∧ i*i + j*j = k*k + l*l) ↔
      ((i = k ∧ j = l) ∨ (i = l ∧ j = k)) := by decide

/-- A nonnegative single-stock overlap bounds any product's odd probability. -/
theorem product_pair_bound (overlap odd : ℝ) (h : 0 ≤ overlap)
    (hread : odd = (1-overlap)/2) : odd ≤ 1/2 := by linarith

/-- An error bound on the observed coincidence frequency of the four-basis
instrument gives twice that error on the inferred odd weight. -/
theorem detector_radius (p measured ε : ℝ) (h : |measured - p| ≤ ε) :
    |(1-2*measured) - (1-2*p)| ≤ 2*ε := by
  rw [show (1-2*measured) - (1-2*p) = -2*(measured-p) by ring, abs_mul]
  simpa using mul_le_mul_of_nonneg_left h (show (0:ℝ) ≤ 2 by norm_num)

/-- The partner-excluded one-port lemma applies to every matrix block of the
two-port coefficient indexed by the other slot. Centering that first slot
then annihilates the complete coefficient. -/
theorem scalar_blocks_and_zero_trace
    (B : Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℂ)
    (hscalar : ∀ i j k l, B i j k l = if i = j then B 0 0 k l else 0)
    (htrace : ∀ k l, B 0 0 k l + B 1 1 k l + B 2 2 k l = 0) :
    ∀ i j k l, B i j k l = 0 := by
  intro i j k l
  have h11 := hscalar 1 1 k l
  have h22 := hscalar 2 2 k l
  simp at h11 h22
  have hz := htrace k l
  rw [h11, h22] at hz
  have h0 : B 0 0 k l = 0 := by linear_combination (1/3 : ℂ) * hz
  rw [hscalar, h0]
  simp

/-- For product unitaries on two intersecting edges every component of their
group commutator outside the common endpoint cancels. -/
theorem isolated_off_endpoint {ι G : Type*} [Group G] (p : ι) (a b : ι → G)
    (h : ∀ k, k ≠ p → a k = 1 ∨ b k = 1) :
    ∀ k, k ≠ p → a k * b k * (a k)⁻¹ * (b k)⁻¹ = 1 := by
  intro k hk
  rcases h k hk with ha | hb
  · simp [ha]
  · simp [hb]

/-- Conjugating an isolated rotation by another product word keeps all
spectator endpoint components equal to the identity. -/
theorem conjugate_off_endpoint {ι G : Type*} [Group G] (p : ι) (a c : ι → G)
    (h : ∀ k, k ≠ p → c k = 1) :
    ∀ k, k ≠ p → a k * c k * (a k)⁻¹ = 1 := by
  intro k hk
  simp [h k hk]

/-- Product of two unit quaternions with the same small rotation angle:
the scalar part is strictly positive for every relative axis dot product ≤ 1. -/
theorem scalar_part_positive (c s t : ℝ) (hangle : s^2 < c^2) (hdot : t ≤ 1) :
    0 < c^2 - s^2*t := by
  nlinarith [mul_nonneg (sq_nonneg s) (sub_nonneg.mpr hdot)]

end OPH.MamenasVisser.BondRecords
