import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.MatchedWindingColour

open scoped ComplexConjugate

/-- Pair the measured fringe with the conjugate of the independently
measured electric fringe before reading the material quadrature. -/
theorem reference_phase (electric material : ℂ) :
    (conj electric * (electric * material)).im =
      Complex.normSq electric * material.im := by
  rw [← mul_assoc, ← Complex.normSq_eq_conj_mul_self]
  simp [Complex.mul_im]

theorem real_material_quadrature (electric : ℂ) (material : ℝ) :
    (conj electric * (electric * (material : ℂ))).im = 0 := by
  rw [reference_phase]
  simp

/-- Conjugate circular preparations on two real axes read the difference
of their two directed entries. A real rotation can therefore give a
nonzero circular contrast even though all its real-axis quadratures vanish. -/
theorem circle_difference (a d b c : ℝ) :
    (((a + d : ℝ) : ℂ) + Complex.I * (b - c)).im / 2 -
      (((a + d : ℝ) : ℂ) - Complex.I * (b - c)).im / 2 = b - c := by
  simp [Complex.mul_im]
  ring

end OPH.MamenasVisser.MatchedWindingColour
