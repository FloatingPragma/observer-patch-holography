import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Pointwise bounds before integration, finite clock correction and exclusion
of exact balance for integer dipole prices on the specified catalogue seam. -/
namespace ReciprocalSeam.CatalogueSource.ClockWork
set_option autoImplicit false

theorem resolvent (y : ℝ) (hy : 0 ≤ y) (hb : y ≤ 1/4) :
    1+y+y^2 ≤ 1/(1-y) ∧ 1/(1-y) ≤ 1+y+(4/3)*y^2 := by
  have hp : 0 < 1-y := by linarith
  constructor
  · rw [le_div_iff₀ hp]
    nlinarith [mul_nonneg hy (sq_nonneg y)]
  · rw [div_le_iff₀ hp]
    nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg y)]

/-- x is the stiffness divided by 36. e is the quadratic work of the
transferred displacement, f its mode clock ratio. The scalar bounds are
obtained by integrating the resolvent for y = x * (1-t²) on [0,1]. -/
theorem from_phases {ι : Type*} [Fintype ι] (e x f : ι → ℝ) (p q r : ℝ)
    (he : ∀ i, 0 ≤ e i)
    (low : ∀ i, 1+(2/3)*x i+(8/15)*(x i)^2 ≤ f i)
    (high : ∀ i, f i ≤ 1+(2/3)*x i+(32/45)*(x i)^2)
    (first : ∑ i, x i * e i = (3/4)*(q-2*p))
    (second : ∑ i, (x i)^2 * e i = (3/16)*(4*q-5*p-r)) :
    (q-2*p)/4 + (4*q-5*p-r)/20 ≤ (∑ i, (f i-1)*e i)/2 ∧
    (∑ i, (f i-1)*e i)/2 ≤ (q-2*p)/4 + (4*q-5*p-r)/15 := by
  have lo : ∑ i, ((2/3)*(x i * e i)+(8/15)*((x i)^2 * e i)) ≤
      ∑ i, (f i-1)*e i := by
    apply Finset.sum_le_sum
    intro i _
    linarith [mul_le_mul_of_nonneg_right (low i) (he i)]
  have hi : ∑ i, (f i-1)*e i ≤
      ∑ i, ((2/3)*(x i * e i)+(32/45)*((x i)^2 * e i)) := by
    apply Finset.sum_le_sum
    intro i _
    linarith [mul_le_mul_of_nonneg_right (high i) (he i)]
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, first, second] at lo hi
  constructor <;> linarith

theorem three_waits (p q r a : ℝ)
    (first : q-2*p = 1/54) (second : r-2*q+p = 11/486)
    (lo : (q-2*p)/4 + (4*q-5*p-r)/20 ≤ a)
    (hi : a ≤ (q-2*p)/4 + (4*q-5*p-r)/15) :
    13/2430 ≤ a ∧ a ≤ 163/29160 := by
  constructor <;> linarith

theorem gap (m : ℤ) (v a : ℝ) (dipole : 204*v = m)
    (lo : 13/2430 ≤ a) (hi : a ≤ 163/29160) :
    ((v+3)^2 - v^2)/72 + a ≠ 0 := by
  have h : m ≤ -320 ∨ -319 ≤ m := by omega
  rcases h with h | h
  · have hm : (m : ℝ) ≤ -320 := by exact_mod_cast h
    intro z
    nlinarith
  · have hm : -319 ≤ (m : ℝ) := by exact_mod_cast h
    intro z
    nlinarith

/-- Cross the same two actions with two backgrounds, without revealing
the action or background to the transverse observer. Retain the labels for
the separate source comparison. -/
noncomputable def mix (t loPark loOpen hiPark hiOpen : ℝ) : ℝ :=
  (1/4+t)*loPark + (1/4-t)*loOpen + (1/4-t)*hiPark + (1/4+t)*hiOpen

theorem unchanged (t park fire : ℝ) :
    mix t park fire park fire = mix 0 park fire park fire := by
  unfold mix
  ring

theorem cross_price (t a b δ : ℝ) :
    mix t a (a-35/2448+δ) b (b+35/1224+δ) -
    mix 0 a (a-35/2448+δ) b (b+35/1224+δ) = t*(35/816) := by
  unfold mix
  ring

assert_no_sorry unchanged
assert_no_sorry cross_price

assert_no_sorry resolvent
assert_no_sorry from_phases
assert_no_sorry three_waits
assert_no_sorry gap
end ReciprocalSeam.CatalogueSource.ClockWork
