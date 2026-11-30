import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.AntisymmetricTransport

/-- Uniform antisymmetric acceptance leaves two distinct relative turns.
An aligned pair has cosine one, while the other solution is a cubic turn. -/
theorem equal_acceptance (c : ℝ) :
    c ^ 2 = (1+c)/2 ↔ c = 1 ∨ c = -(1/2) := by
  constructor
  · intro accepted
    have factor : (c-1)*(2*c+1) = 0 := by
      calc
        (c-1)*(2*c+1) = 2*c^2-c-1 := by ring
        _ = 0 := by linarith only [accepted]
    rcases mul_eq_zero.mp factor with aligned | cubic
    · left
      linarith
    · right
      linarith
  · rintro (rfl | rfl) <;> norm_num

/-- Applying a shared scalar to both one-port preparations squares the
phase in every signed two-port amplitude. -/
theorem pair_phase (z a b c d : ℂ) :
    (z*a)*(z*b) - (z*c)*(z*d) = z^2 * (a*b-c*d) := by
  ring

end OPH.MamenasVisser.AntisymmetricTransport
