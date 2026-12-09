import Mathlib.Algebra.Algebra.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic

namespace OPH.NeutralGradient

def ad {A : Type*} [Ring A] (a b : A) : A := a * b - b * a

/-- An arbitrarily changing scalar field-energy offset has no local commutator. -/
theorem scalar_invisible {K A : Type*} [CommSemiring K] [Ring A] [Algebra K A]
    (c : K) (h o : A) : ad (h + algebraMap K A c) o = ad h o := by
  simp only [ad, add_mul, mul_add, Algebra.commutes c o]
  abel

abbrev Three := Matrix (Fin 3) (Fin 3) ℝ

noncomputable def release (z : ℝ) : Three :=
  (1/4 : ℝ) • !![1,z,0; z,2,z; 0,z,1]

noncomputable def generator (l c r b : ℝ) : Three :=
  !![b+l,-1/2,0; -1/2,2*b+c,-1/2; 0,-1/2,b+r]

def position : Three := !![1,0,0; 0,0,0; 0,0,-1]

/-- D/u approaches minus parity times half the endpoint energy difference.
    Here D'' is the negative expected double commutator and u''(0)=1/2. -/
theorem short_pulse (z l c r b : ℝ) :
    -2 * Matrix.trace (release z * ad (generator l c r b) (ad (generator l c r b) position)) =
    -z * (l-r)/2 := by
  simp [ad, release, generator, position, Matrix.trace, Matrix.diag, Matrix.mul_apply,
    Fin.sum_univ_three]
  ring

end OPH.NeutralGradient
