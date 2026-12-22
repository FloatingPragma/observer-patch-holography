import Mathlib

namespace OPH.MamenasVisser.ElectricResponse

/-- With a pure terminal clock its self-SWAP is always positive. Either sign from
the other self-comparison permits an active booking exactly on a negative cross-SWAP. -/
theorem pure_clock_booking (selfPlus overlap : ℝ) :
    selfPlus * (1 - (1 + overlap) / 2) +
        (1 - selfPlus) * (1 - (1 + overlap) / 2) = (1 - overlap) / 2 := by ring

/-- Subtract two native receiver means and divide out the common calibrated clock gain. -/
theorem calibrated_difference (opposite like idle turned : ℝ) (h : turned ≠ idle) :
    (((1 - opposite) * idle + opposite * turned) -
      ((1 - like) * idle + like * turned)) / (turned - idle) = opposite - like := by
  have nz : turned - idle ≠ 0 := sub_ne_zero.mpr h
  field_simp
  ring

/-- A terminal law which is constant on all remote words survives marginalization. -/
theorem upstream_marginal {W R : Type*} [Fintype W] (weight : W → ℝ) (meter : R → ℝ)
    (complete : ∑ w, weight w = 1) (r : R) :
    ∑ w, weight w * meter r = meter r := by
  rw [← Finset.sum_mul, complete, one_mul]

noncomputable def relay (gains : List ℝ) (activation : ℝ) : ℝ :=
  match gains with
  | [] => activation
  | gain :: rest => relay rest (gain * activation)

/-- Each pass starts a fresh waiting stock. A held predecessor gives zero activation. -/
theorem relay_product (gains : List ℝ) (p : ℝ) : relay gains p = p * gains.prod := by
  induction gains generalizing p with
  | nil => simp [relay]
  | cons g gs ih => simp [relay, ih, mul_left_comm, mul_assoc]

theorem relay_difference (gains : List ℝ) (p q : ℝ) :
    relay gains p - relay gains q = (p - q) * gains.prod := by
  simp only [relay_product]
  ring

theorem relay_contraction (gains : List ℝ) (c : ℝ) (hc : 0 ≤ c)
    (bounds : ∀ g ∈ gains, 0 ≤ g ∧ g ≤ c) :
    0 ≤ gains.prod ∧ gains.prod ≤ c ^ gains.length := by
  induction gains with
  | nil => simp
  | cons g gs ih =>
    obtain ⟨hg, hgc⟩ := bounds g (by simp)
    obtain ⟨hp, hpc⟩ := ih (fun x hx => bounds x (by simp [hx]))
    constructor
    · simpa using mul_nonneg hg hp
    · simpa [pow_succ, mul_comm] using mul_le_mul hgc hpc hp hc

/-- For graph radii 1, 2 and 3 no offset can turn a contact-only nonzero response
into a Coulomb law. -/
theorem three_shells (a b d : ℝ) (h₁ : b + a = d) (h₂ : b + a / 2 = 0)
    (h₃ : b + a / 3 = 0) : d = 0 := by linarith

end OPH.MamenasVisser.ElectricResponse
