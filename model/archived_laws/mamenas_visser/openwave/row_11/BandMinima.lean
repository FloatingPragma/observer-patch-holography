import OPHScreen.ClockedMatterWaveRecords

namespace OPH.MamenasVisser.BandMinima

/-- The clocked guide is a direct instance of the OPH finite phase shell. -/
theorem actual_shell {E g q : ℝ}
    (h : Real.cos (2*E) = Real.cos (2*g)*Real.cos (2*q)) :
    Real.sin E ^ 2 = Real.sin g ^ 2 + Real.cos (2*g)*Real.sin q ^ 2 := by
  have arg : Real.cos (2*E) =
      Real.cos (Real.pi/2) * Real.cos (Real.pi/2-2*g) +
      Real.sin (Real.pi/2) * Real.sin (Real.pi/2-2*g) * Real.cos (2*q) := by
    simpa [Real.sin_sub, Real.cos_pi_div_two, Real.sin_pi_div_two] using h
  have shell := OPH.ClockedMatterWave.lattice_phase_shell arg
  rw [show 2*E/2=E by ring, show 2*q/2=q by ring,
      show (Real.pi/2-(Real.pi/2-2*g))/2=g by ring] at shell
  simpa [Real.sin_sub, Real.cos_pi_div_two, Real.sin_pi_div_two] using shell

/-- A positive measured coefficient determines the minimum and all of its
minimizing wave numbers, including beyond the measured finite samples. -/
theorem minimum_on_released_band {E g q : ℝ}
    (ht : Real.cos (2*E) = Real.cos (2*g)*Real.cos (2*q))
    (positive : 0 < Real.cos (2*g)) :
    Real.sin g ^ 2 ≤ Real.sin E ^ 2 ∧
      (Real.sin E ^ 2 = Real.sin g ^ 2 ↔ Real.sin q = 0) := by
  rw [actual_shell ht]
  constructor
  · nlinarith [mul_nonneg positive.le (sq_nonneg (Real.sin q))]
  · constructor
    · intro h
      have hv : Real.cos (2*g) * Real.sin q ^ 2 = 0 := by linarith
      have zero := (mul_eq_zero.mp hv).resolve_left positive.ne'
      exact (sq_eq_zero_iff.mp zero)
    · intro h
      simp [h]

/-- A detector, even one optimized over all three possible guesses, cannot identify
three equally likely tags perfectly when only two common lines carry the tag weights. -/
theorem any_frequency_reader (p f0 f1 : Fin 3 → ℝ) (lo hi : ℝ)
    (hl : ∀ i, lo ≤ p i) (hh : ∀ i, p i ≤ hi)
    (hz : ∀ i, 0 ≤ f0 i) (ho : ∀ i, 0 ≤ f1 i)
    (s0 : ∑ i, f0 i = 1) (s1 : ∑ i, f1 i = 1) :
    (∑ i, ((1-p i)*f0 i + p i*f1 i))/3 ≤ (1+hi-lo)/3 := by
  have sum_bound : (∑ i, ((1-p i)*f0 i + p i*f1 i)) ≤
      ∑ i, ((1-lo)*f0 i + hi*f1 i) := by
    exact Finset.sum_le_sum fun i _ => add_le_add
      (mul_le_mul_of_nonneg_right (by linarith [hl i]) (hz i))
      (mul_le_mul_of_nonneg_right (hh i) (ho i))
  have upper_sum : (∑ i, ((1-lo)*f0 i + hi*f1 i)) = (1-lo)+hi := by
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, s0, s1]
    ring
  rw [upper_sum] at sum_bound
  linarith

end OPH.MamenasVisser.BandMinima
