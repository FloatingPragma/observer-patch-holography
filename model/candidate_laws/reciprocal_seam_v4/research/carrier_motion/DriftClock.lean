import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.DriftClock

/-- The two prefix hits are individually readable from one flux. -/
theorem prefix_tags (u l v m : ℕ) (hu : u ≤ 1) (hv : v ≤ 1)
    (h : u + 4*l = v + 4*m) : u = v ∧ l = m := by omega

/-- Recover one diagonal from three off-diagonal comparisons.
The primes stand for the corresponding conjugates. -/
theorem triple {K : Type*} [Field K] (a b' c a' : K)
    (h : c * b' ≠ 0) :
    (a*b')*(c*a')/(c*b') = a*a' := by
  apply (div_eq_iff h).mpr
  ring

/-- A three-point waiting law kills its selected phase. -/
theorem kill {K : Type*} [Field K] (z : K) (hz : z ≠ 0) :
    1 - (z + z⁻¹)*z + z^2 = 0 := by
  field_simp
  ring

/-- A pending and an advanced disjoint tag cannot both have error
under .178 if the transition probability exceeds .1272. -/
theorem passage (p e f : ℝ) (h : (1272:ℝ)/10000 < p)
    (he : 0 ≤ e) (hf : 0 ≤ f) (hs : p ≤ (e+f)^2) :
    (178:ℝ)/1000 < e ∨ (178:ℝ)/1000 < f := by
  by_contra! low
  have h1 : e+f ≤ (356:ℝ)/1000 := by linarith
  nlinarith [mul_nonneg (add_nonneg he hf) (sub_nonneg.mpr h1)]

/-- Grouping the local charge into three spectral values. -/
theorem charge (x : ℝ) :
    (x*(x+3)/4) + ((1-x)*(x+3)/3) + x*(x-1)/12 = 1 := by ring

assert_no_sorry prefix_tags
assert_no_sorry triple
assert_no_sorry kill
assert_no_sorry passage
assert_no_sorry charge

end ReciprocalSeamV4.DriftClock
