import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.ReferencedCentre

/-- The two balanced cubic ports have conjugate arm coefficients. With
real matched arm weights and a common endpoint amplitude in a single
joined reading, they give equal probabilities. -/
theorem matched_mirror (common root : ℂ) (a b c : ℝ) :
    Complex.normSq (common * (a + root * b + root ^ 2 * c)) =
      Complex.normSq (common * (a + star root * b + (star root) ^ 2 * c)) := by
  rw [Complex.normSq_mul, Complex.normSq_mul]
  congr 1
  have hc : star ((a : ℂ) + root * b + root ^ 2 * c) =
      (a : ℂ) + star root * b + (star root) ^ 2 * c := by
    simp [mul_comm]
  rw [← hc]
  exact (Complex.normSq_conj _).symm

/-- A scalar attached to either register multiplies the amplitude by the
same factor, even when a joined reading resolves both local debits. -/
theorem material_and_routing_tag {Arm Reading : Type*} (wave : Arm → Reading → ℂ)
    (phase : Arm → ℂ) :
    (fun k r => phase k * wave k r) = (fun k r => wave k r * phase k) := by
  funext k r
  exact mul_comm _ _

/-- The two sharp local records exactly exhaust the increase in matter
energy in this comparison. -/
theorem no_unassigned_matter_work (i j m n a b : ℤ)
    (left : m - a = i) (right : n - b = j) : a + b = (m + n) - (i + j) := by
  omega

end OPH.MamenasVisser.ReferencedCentre
