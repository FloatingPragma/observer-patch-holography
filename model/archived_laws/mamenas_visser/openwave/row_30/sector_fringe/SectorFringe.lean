import Mathlib

namespace OPH.SectorFringe

/-- A discovery at one owner multiplies either rail's conditional amplitude
by the same input winding. Later material and record operations cannot see it. -/
theorem common_owner_factor (z a b sign : ℂ) :
    (z*a + sign*(z*b))/2 = z*((a+sign*b)/2) := by ring

/-- A fixed discovery output gives a rank-one map on the two incoming rails. -/
theorem discovery_determinant (a b x y : ℂ) :
    (a*x)*(b*y) - (a*y)*(b*x) = 0 := by ring

/-- A history-dependent phase cannot enlarge the all-start matched return when
each occupied-site matrix element is bounded, even with all histories retained. -/
theorem public_frame_bound {ι : Type*} [Fintype ι]
    (w : ι → ℝ) (z frame : ι → ℂ) (r : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1)
    (hz : ∀ i, ‖z i‖ ≤ r) (hf : ∀ i, ‖frame i‖ = 1) :
    ‖∑ i, ((w i : ℂ) * frame i * z i)‖ ≤ r := by
  calc
    _ ≤ ∑ i, ‖((w i : ℂ) * frame i * z i)‖ := norm_sum_le _ _
    _ ≤ ∑ i, w i * r := Finset.sum_le_sum fun i _ => by
      rw [norm_mul, norm_mul, hf, mul_one, Complex.norm_real, Real.norm_eq_abs,
        abs_of_nonneg (hw i)]
      exact mul_le_mul_of_nonneg_left (hz i) (hw i)
    _ = r := by rw [← Finset.sum_mul, hs, one_mul]

/-- An equally spaced real-frequency mode requires x₂+x₀=2cos(ω)x₁ for each
Cartesian read. A response initially equal to one cannot satisfy that after two
returns with norm bounded by r<1/3. -/
theorem excludes_recurrence {x₁ x₂ c r : ℝ}
    (h₁ : |x₁| ≤ r) (h₂ : |x₂| ≤ r) (hc : |c| ≤ 1) (hr : 3*r < 1) :
    x₂ + 1 ≠ 2*c*x₁ := by
  intro h
  have he : (1 : ℝ) = 2*c*x₁ - x₂ := by linarith
  have hh : 1 ≤ 2*r+r := calc
    (1 : ℝ) = |2*c*x₁-x₂| := by rw [← he, abs_one]
    _ ≤ |2*c*x₁| + |x₂| := abs_sub _ _
    _ = 2 * (|c| * |x₁|) + |x₂| := by
      rw [abs_mul, abs_mul, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 2)]
      ring
    _ ≤ 2*(1*r) + r := by
      have hp := mul_le_mul hc h₁ (abs_nonneg _) (by norm_num : (0:ℝ) ≤ 1)
      linarith
    _ = _ := by ring
  linarith

end OPH.SectorFringe
