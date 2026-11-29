import Mathlib.Algebra.Star.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.RestReference

/-- Twice the full channel of its Hadamard-rotated pair of Kraus operators.
Divide by two to account for the two 1/√2 factors per output term. -/
theorem erase_same_unread {A : Type*} [Ring A] [StarRing A] (a b x : A) :
    (a+b)*x*star (a+b) + (a-b)*x*star (a-b) =
    (a*x*star a+b*x*star b) + (a*x*star a+b*x*star b) := by
  rw [star_add, star_sub]
  noncomm_ring

/-- A common scalar phase cancels in the measured one-mark two-rail coherence. -/
theorem fixed_total_phase (a b z : ℂ) (unit : z * star z = 1) :
    (z*a) * star (z*b) = a*star b := by
  rw [star_mul]
  calc
    z * a * (star b * star z) = (z * star z) * (a * star b) := by ring
    _ = a * star b := by rw [unit, one_mul]

/-- A native service preserving the single-mark subspace cannot reach a
disjoint zero-mark terminal bin, with any number-neutral optical spectator. -/
theorem native_conversion_zero {A : Type*} [Ring A] (k one empty : A)
    (preserves : k*one = one*k) (different : empty*one = 0) :
    empty*(k*one) = 0 := by rw [preserves, ← mul_assoc, different, zero_mul]

/-- Equal drifts of the material phase and conjugate pointer phase leave
the converter's measured rate unchanged at a fixed optical standard. -/
theorem reference_gauge (material optical pointer drift : ℝ) :
    (material+drift)-optical-(pointer+drift) = material-optical-pointer := by ring

/-- Positive short-step overlaps make the sign of the cyclic read the sign
of the final orbital return, including when that return is negative. -/
theorem cyclic_sign (short closing : ℝ) (positive : 0 < short) :
    short * closing < 0 ↔ closing < 0 := by
  simpa using (mul_lt_mul_iff_right₀ positive : short * closing < short * 0 ↔ closing < 0)

end OPH.MamenasVisser.RestReference
