import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.MatchedBridgePhase

/-- Identical positive-gain phases at two matched returns imply an
exactly real cross product. A nonzero imaginary wedge excludes a common
phase on the pair before testing for a particular root. -/
theorem common_phase_zero_wedge (r s : ℝ) (phase : ℂ) :
    (((r : ℂ) * phase) * star ((s : ℂ) * phase)).im = 0 := by
  simp [Complex.mul_im, Complex.mul_re]
  ring

/-- Matching each path's marked return by a real attenuation
leaves precisely the difference between its marked return and that
attenuation in the residual comparison. The neutral amplitudes include parity. -/
theorem subtract_matched_paths {ι : Type*} (paths : Finset ι)
    (marked neutral : ι → ℂ) (gain : ι → ℝ) :
    (∑ p ∈ paths, marked p * neutral p) -
        (∑ p ∈ paths, (gain p : ℂ) * neutral p) =
      ∑ p ∈ paths, (marked p - (gain p : ℂ)) * neutral p := by
  rw [← Finset.sum_sub_distrib]
  simp_rw [sub_mul]

/-- Unit-modulus address controls move phase while preserving the population
of every terminal work label. -/
theorem phase_preserves_work (root branch : ℂ)
    (normal : Complex.normSq root = 1) :
    Complex.normSq (root * branch) = Complex.normSq branch := by
  rw [Complex.normSq_mul, normal, one_mul]

end OPH.MamenasVisser.MatchedBridgePhase
