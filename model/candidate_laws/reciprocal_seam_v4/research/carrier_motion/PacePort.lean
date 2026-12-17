import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PacePort
open scoped InnerProductSpace

/-- A pulse with eigenvalues 0,1,-1 produces only first and second
sine harmonics in the odd part. Recover the derivative at zero. -/
theorem slope (b c : ℝ) :
    (1 - Real.sqrt 2)*b + 2*(Real.sqrt 2/2*b+c) = b+2*c := by ring

/-- Equal nonzero handed readings are incompatible with reversing all
three generators by one conjugation. -/
theorem handed (x y : ℝ) (hx : x < 0) (hy : y < 0) : x ≠ -y := by
  intro h
  linarith

/-- When pure rays return with certainty the isometry sends each to a
product with a possible memory. A nonzero overlap forces the memory
inner product to be one. -/
theorem overlap {K : Type*} [Field K] (a b : K) (ha : a ≠ 0)
    (iso : a*b = a) : b = 1 := by
  apply mul_left_cancel₀ ha
  rw [iso, mul_one]

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Equality of unit responses follows from their signed comparison.
Also applies to the real part of the environment inner product. -/
theorem coincide (x y : V) (hx : ‖x‖^2 = 1)
    (hy : ‖y‖^2 = 1) (hxy : ⟪x,y⟫_ℝ = 1) : x = y := by
  apply sub_eq_zero.mp
  apply norm_eq_zero.mp
  apply sq_eq_zero_iff.mp
  rw [norm_sub_sq_real,hx,hy,hxy]
  norm_num

omit [InnerProductSpace ℝ V] in
/-- The two repeated directions and the three other matches close the
directed loop without choosing coordinates. -/
theorem closes (a b c : V) : a+c-b-a-c+b = 0 := by abel

assert_no_sorry slope
assert_no_sorry handed
assert_no_sorry overlap
assert_no_sorry coincide
assert_no_sorry closes

end ReciprocalSeamV4.PacePort
