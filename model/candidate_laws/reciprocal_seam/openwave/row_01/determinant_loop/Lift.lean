import Mathlib.Algebra.Group.Int.Units
import Mathlib.Algebra.Ring.Divisibility.Basic
import Mathlib.Tactic.Ring

/-! Arithmetic of an effective weak circle with weights p,q. Interpret a
turn of the double only when p+q ≠ 0. The identification of a physical
electric circle and of any path in it is a separate hypothesis. -/

namespace ReciprocalSeam.DeterminantLoop

variable {p q n : ℤ}

/-- Reduction to a faithful circle removes the common divisor. -/
def Primitive (p q : ℤ) : Prop := ∃ a b : ℤ, a * p + b * q = 1

/-- Both weak phases return after n turns of the determinant. -/
theorem return_iff (prim : Primitive p q) (n : ℤ) :
    (p + q ∣ n * p ∧ p + q ∣ n * q) ↔ p + q ∣ n := by
  constructor
  · rintro ⟨hp, hq⟩
    obtain ⟨a, b, h⟩ := prim
    have e : n = a * (n * p) + b * (n * q) := by
      calc
        n = n * (a * p + b * q) := by rw [h, mul_one]
        _ = _ := by ring
    rw [e]
    exact dvd_add (dvd_mul_of_dvd_right hp a) (dvd_mul_of_dvd_right hq b)
  · exact fun h => ⟨dvd_mul_of_dvd_left h p, dvd_mul_of_dvd_left h q⟩

/-- Reading only a relative phase loses the central sign. -/
theorem ray_return_iff (prim : Primitive p q) (n : ℤ) :
    p + q ∣ n * (p - q) ↔ p + q ∣ 2 * n := by
  have hsum := dvd_mul_of_dvd_right (dvd_refl (p + q)) n
  constructor
  · intro h
    apply (return_iff prim (2 * n)).mp
    constructor
    · rw [show 2 * n * p = n * (p + q) + n * (p - q) by ring]
      exact dvd_add hsum h
    · rw [show 2 * n * q = n * (p + q) - n * (p - q) by ring]
      exact dvd_sub hsum h
  · intro h
    rw [show n * (p - q) = 2 * n * p - n * (p + q) by ring]
    exact dvd_sub (dvd_mul_of_dvd_left h p) hsum

/-- The two weights in double units are integers iff the degree is a unit. -/
theorem single_valued_iff (prim : Primitive p q) :
    (p + q ∣ p ∧ p + q ∣ q) ↔ p + q = 1 ∨ p + q = -1 := by
  simpa only [one_mul, isUnit_iff_dvd_one.symm, Int.isUnit_iff] using return_iff prim 1

/-- Coprime determinant windings of two identified closed paths suffice.
One primitive path is the case of windings ±1 and 0. -/
theorem coprime_windings (r s : ℤ)
    (h : Primitive ((p + q) * r) ((p + q) * s)) :
    p + q = 1 ∨ p + q = -1 := by
  obtain ⟨a, b, e⟩ := h
  apply Int.isUnit_iff.mp
  exact IsUnit.of_mul_eq_one (a * r + b * s) (by
    calc
      _ = a * ((p + q) * r) + b * ((p + q) * s) := by ring
      _ = 1 := e)

end ReciprocalSeam.DeterminantLoop

#print axioms ReciprocalSeam.DeterminantLoop.return_iff
#print axioms ReciprocalSeam.DeterminantLoop.ray_return_iff
#print axioms ReciprocalSeam.DeterminantLoop.single_valued_iff
#print axioms ReciprocalSeam.DeterminantLoop.coprime_windings
