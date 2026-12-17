import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The one remaining choice after two within-track tetrahedra.
    The common base is the plane of the three shared markers. -/
namespace ReciprocalSeamV4.AxisPair

/-- Nonzero heights with known magnitudes. The common response
determinant scale can have either sign. -/
theorem shared_side (k h g H G : ℝ)
    (dh : h*h = H*H) (dg : g*g = G*G)
    (hh : 0 < H) (hg : 0 < G)
    (sign : 0 < (k*h)*(k*g)) :
    h*g = H*G := by
  have same : 0 < h*g := by
    by_contra! bad
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (mul_self_nonneg k) bad]
  have sq : h*g*(h*g) = H*G*(H*G) := by
    calc
      _ = h*h*(g*g) := by ring
      _ = _ := by rw [dh,dg]; ring
  nlinarith [mul_pos hh hg]

/-- The reflected square is larger by four times the height product. -/
theorem reflection_gap (p h g : ℝ) :
    (p + (h+g)^2) - (p + (h-g)^2) = 4*h*g := by ring

/-- In the equal-height case with coinciding in-plane displacement,
the first lower velocity is predicted by two later velocities.
The first and third intervals have the same positive duration. -/
theorem velocity (a b c d e Δ v w u : ℝ)
    (h : 0 < Δ) (parallelogram : e-a = d-b)
    (first : Δ*v = a-e) (late : Δ*w = c-b)
    (other : Δ*u = d-c) : v+w+u = 0 := by
  apply (mul_left_cancel₀ h.ne')
  rw [mul_add,mul_add,mul_zero]
  linarith

/-- At each corner, denominators and numerators have been negated so
the denominator is positive. Interpolation preserves a one-sided ratio
bound. The same lemma with negated numerators gives the lower bound. -/
theorem ratio_bound {ι : Type*} [Fintype ι] (p q w : ι → ℝ) (b : ℝ)
    (mass : 0 < ∑ i, w i * p i) (hw : ∀ i, 0 ≤ w i)
    (bound : ∀ i, q i ≤ b * p i) :
    (∑ i, w i * q i) / (∑ i, w i * p i) ≤ b := by
  apply (div_le_iff₀ mass).2
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  calc
    _ ≤ w i * (b * p i) := mul_le_mul_of_nonneg_left (bound i) (hw i)
    _ = _ := by ring

assert_no_sorry ratio_bound
assert_no_sorry shared_side
assert_no_sorry reflection_gap
assert_no_sorry velocity
end ReciprocalSeamV4.AxisPair
