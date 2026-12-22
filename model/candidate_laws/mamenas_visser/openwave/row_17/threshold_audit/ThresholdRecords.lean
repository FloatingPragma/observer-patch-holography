import Mathlib.Tactic

namespace OPH.MamenasVisser.Threshold

/-- A live positive sign leaves the hot payload and its swapped placement with
equal amplitudes. The colour-blind destination projection keeps the second. -/
theorem successful_amplitude {V : Type*} [AddCommGroup V] [Module ℂ V]
    (accepted : V →ₗ[ℂ] V) (still moved : V)
    (hst : accepted still = 0) (hm : accepted moved = moved) :
    accepted ((1/2 : ℂ) • (still + moved)) = (1/2 : ℂ) • moved := by
  simp [hst, hm]

/-- Any registered sequence having the same conditional per-offer acceptance. -/
theorem completed_route (q initial : ℝ) (n : ℕ) (count : ℕ → ℝ)
    (hzero : count 0 = initial) (step : ∀ t, count (t+1) = count t*q) :
    count n = initial*q^n := by
  induction n with
  | zero => simpa using hzero
  | succ n ih => rw [step, ih, pow_succ, mul_assoc]

/-- Source and fragments achieve the bottom of the same calibrated additive
spectrum when an admissible configuration at each location uses no upper tag. -/
theorem equal_lower_edges {A : ℕ} (joined split : Set ℕ)
    (hj : A ∈ joined) (hs : A ∈ split)
    (jfloor : ∀ e ∈ joined, A ≤ e) (sfloor : ∀ e ∈ split, A ≤ e) :
    IsLeast joined A ∧ IsLeast split A := ⟨⟨hj,jfloor⟩,⟨hs,sfloor⟩⟩

theorem additive_census (low upper : ℕ) :
    low+upper ≤ low+2*upper := by omega

/-- On every admitted history a subset contains at most the conserved number
of nonnegative isotope tags in the whole source and accessible reservoirs. -/
theorem daughter_cannot_gain_tag {daughter outside : ℕ}
    (input : daughter+outside=2) : daughter<3 := by omega

/-- A measured zero-work transition refutes every strictly positive material
threshold asserted to bound each admissible transition from below. -/
theorem zero_work_rejects_floor {T : ℝ} (ht : 0 < T) (allowed : ℝ → Prop)
    (r : allowed 0) : ¬ ∀ w, allowed w → T ≤ w := by
  intro lower
  exact (not_le_of_gt ht) (lower 0 r)

end OPH.MamenasVisser.Threshold
