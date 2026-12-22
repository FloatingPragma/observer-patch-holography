import Mathlib.Tactic

namespace OPH.MamenasVisser.ColourQuartet

/-- Imaginary part of (x + iy) times the conjugate of (u + iv). -/
def signedArea (x y u v : ℝ) : ℝ := y*u-x*v

theorem real_word (a b : ℝ) : signedArea a 0 b 0 = 0 := by
  simp [signedArea]

theorem conjugate (a b c d : ℝ) :
    signedArea a (-b) c (-d) = -signedArea a b c d := by
  unfold signedArea
  ring

/-- Three complex row overlaps summing to zero have equal cyclic signed areas.
Row orthogonality gives the hypotheses. Applying the same identity to the
columns relates quartets of different row pairs. -/
theorem cyclic (x y u v s t : ℝ) (h : x + u + s = 0) (k : y + v + t = 0) :
    signedArea x y u v = signedArea u v s t := by
  have hs : s = -x-u := by linarith
  have ht : t = -y-v := by linarith
  rw [hs,ht]
  unfold signedArea
  ring

/-- Both alternatives acquire the same phase when input/output rays are
rephased. The two-path signed area is invariant under that common unit phase. -/
theorem convention (a b c d p q : ℝ) (unit : p^2+q^2=1) :
    signedArea (a*p-b*q) (a*q+b*p) (c*p-d*q) (c*q+d*p) = signedArea a b c d := by
  unfold signedArea
  linear_combination (b*c-a*d)*unit

end OPH.MamenasVisser.ColourQuartet
