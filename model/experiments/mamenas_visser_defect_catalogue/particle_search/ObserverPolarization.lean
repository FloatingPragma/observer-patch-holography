import Mathlib.Tactic

namespace OPH.MamenasVisser.Polarization

/-- Squared norm of the real symmetric part of a Hermitian triplet. -/
def realNorm (a b c u v w : ℝ) : ℝ :=
  a^2 + b^2 + c^2 + 2*(u^2 + v^2 + w^2)

/-- Sum of squared real-axis overlaps, before dividing by the common squared
    axis normalization. The three off-diagonals are yz, zx and xy. -/
def sixNumerators (f a b c u v w : ℝ) : ℝ :=
  (b + f^2*c + 2*f*u)^2 + (b + f^2*c - 2*f*u)^2 +
  (c + f^2*a + 2*f*v)^2 + (c + f^2*a - 2*f*v)^2 +
  (a + f^2*b + 2*f*w)^2 + (a + f^2*b - 2*f*w)^2

theorem six_axes (f a b c u v w : ℝ) (hf : f^2 = f + 1) :
    5 * sixNumerators f a b c u v w =
      2 * (1 + f^2)^2 * ((a+b+c)^2 + 2 * realNorm a b c u v w) := by
  have h4 : f^4 = 3*f+2 := by linear_combination (f^2+f+2)*hf
  unfold sixNumerators realNorm
  ring_nf
  simp only [h4, hf]
  ring

/-- From the same trace-one material, the six real overlaps and the three
    opposite circular differences return the same rotation-invariant reading.
    Here i,j,k are the imaginary yz,zx,xy entries, and t is the SWAP mean. -/
theorem readers_agree (f a b c u v w i j k t : ℝ) (hf : f^2 = f + 1)
    (traceOne : a+b+c = 1)
    (purity : t = realNorm a b c u v w + 2*(i^2+j^2+k^2)) :
    5 * sixNumerators f a b c u v w / (2*(1+f^2)^2) - 1 - t =
      t - ((2*i)^2 + (2*j)^2 + (2*k)^2) := by
  rw [six_axes f a b c u v w hf, traceOne, purity]
  have positive : 0 < 1+f^2 := by positivity
  field_simp
  ring

end OPH.MamenasVisser.Polarization
