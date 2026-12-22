import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.CyclicOpticalRecoil

/-- The guarded reflection transfers the signed photon winding into material
    winding measured in photon units. The initial material winding is zero. -/
theorem reflected_winding (a b m K direction : ℤ) (guard : a + b = m * K) :
    direction * a + K * 0 = direction * (-b) + K * (direction * m) := by
  linear_combination direction * guard

/-- The half-trace shell relates the rest line `g`, its signed increment `T`,
    and the independent cyclic phase `q`. -/
theorem finite_rest_equation {g T q : ℝ}
    (shell : Real.cos (g + T) = Real.cos g * Real.cos q) :
    Real.sin g * Real.sin T = Real.cos g * (Real.cos T - Real.cos q) := by
  rw [Real.cos_add] at shell
  linear_combination -shell

/-- Read the rest line from the signed energy increment and the measured
    phase on the principal tangent branch. -/
theorem finite_rest_line {g T q : ℝ}
    (shell : Real.cos (g + T) = Real.cos g * Real.cos q)
    (restLower : -(Real.pi / 2) < g) (restUpper : g < Real.pi / 2)
    (increment : Real.sin T ≠ 0) :
    g = Real.arctan ((Real.cos T - Real.cos q) / Real.sin T) := by
  have restCos : Real.cos g ≠ 0 := (Real.cos_pos_of_mem_Ioo ⟨restLower, restUpper⟩).ne'
  have tangent : Real.tan g = (Real.cos T - Real.cos q) / Real.sin T := by
    rw [Real.tan_eq_sin_div_cos]
    exact (div_eq_div_iff restCos increment).2 (by
      simpa [mul_comm] using finite_rest_equation shell)
  rw [← tangent, Real.arctan_tan restLower restUpper]

/-- In a common unit-speed continuum shell, each nonzero signed increment
    uniquely fixes the proposed rest line. -/
theorem continuum_rest_line {g T p : ℝ} (increment : T ≠ 0)
    (shell : (g + T) ^ 2 = g ^ 2 + p ^ 2) :
    g = (p ^ 2 - T ^ 2) / (2 * T) := by
  have denominator : 2 * T ≠ 0 := mul_ne_zero (by norm_num) increment
  apply (eq_div_iff denominator).2
  linear_combination shell

/-- Two separated bounds on the rest line inferred in that same unit exclude
    an exact common continuum shell on the two measured settings. -/
theorem continuum_shell_separated {g T₁ T₂ p₁ p₂ hi₁ lo₂ : ℝ}
    (increment₁ : T₁ ≠ 0) (increment₂ : T₂ ≠ 0)
    (firstUpper : (p₁ ^ 2 - T₁ ^ 2) / (2 * T₁) ≤ hi₁)
    (secondLower : lo₂ ≤ (p₂ ^ 2 - T₂ ^ 2) / (2 * T₂)) (separated : hi₁ < lo₂) :
    ¬ ((g + T₁) ^ 2 = g ^ 2 + p₁ ^ 2 ∧ (g + T₂) ^ 2 = g ^ 2 + p₂ ^ 2) := by
  rintro ⟨shell₁, shell₂⟩
  rw [← continuum_rest_line increment₁ shell₁] at firstUpper
  rw [← continuum_rest_line increment₂ shell₂] at secondLower
  exact (not_lt_of_ge (secondLower.trans firstUpper)) separated

end OPH.MamenasVisser.CyclicOpticalRecoil
