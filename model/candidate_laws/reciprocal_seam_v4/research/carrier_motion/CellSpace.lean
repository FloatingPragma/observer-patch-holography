import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Comparison algebra for the colour survey, displacement and controls.
    The detector bounds and the finite response inverse are separate inputs. -/
namespace ReciprocalSeamV4.CellSpace

/-- An intermediate endpoint cancels, even with noncommuting turns. -/
theorem telescope {G : Type} [Group G] (i j k : G) :
    (k * j⁻¹) * (j * i⁻¹) = k * i⁻¹ := by
  simp [mul_assoc]

/-- Component of the sum of the six commutator slopes. The omitted
    parallel half-turn has zero contribution. -/
theorem slope (x frame : ℝ) (tight : frame = 2*x) :
    2 * (6*x-frame) = 8*x := by linarith

/-- Tracing the second derivative of orthogonality gives the square
    of the endpoint displacement in units of the measured contact. -/
theorem range (x y z traceSecond : ℝ)
    (orth : 2*traceSecond + 2*(2*((8*x)^2+(8*y)^2+(8*z)^2)) = 0) :
    -3*(traceSecond/3)/128 = x^2+y^2+z^2 := by linarith

variable {I : Type} [Fintype I]

/-- One component of the centred distance identity. Sum this over
    the three measured components to recover the squared speed. -/
theorem centred (a x : I → ℝ) (ha : ∑ i, a i = 0) :
    - (∑ i, ∑ j, a i * a j * (x i - x j)^2) / 2 = (∑ i, a i*x i)^2 := by
  have expand : ∀ i j, a i * a j * (x i - x j)^2 =
      (a i*x i^2)*a j + a i*(a j*x j^2) - (2*(a i*x i))*(a j*x j) := by
    intro i j
    ring
  simp_rw [expand, Finset.sum_sub_distrib, Finset.sum_add_distrib]
  simp only [← Finset.mul_sum, ← Finset.sum_mul, ha, mul_zero, zero_mul,
    Finset.sum_const_zero]
  ring

/-- The last three inverse rows, paired with a displacement, give a
    valid classical mixture throughout the certified centred ball. -/
theorem reachable {P X : Type} [AddCommGroup P] [AddCommGroup X]
    (p : (I → ℝ) →+ P) (x : (I → ℝ) →+ X)
    (base : I → ℝ) (shift : X → I → ℝ) (d : X)
    (normalize : ∑ i, base i = 1)
    (small : ∀ i, |shift d i| ≤ base i)
    (zero : ∑ i, shift d i = 0)
    (same : p (shift d) = 0) (next : x (shift d) = d) :
    ∃ w : I → ℝ, (∀ i, 0 ≤ w i) ∧ (∑ i, w i = 1) ∧
      p w = p base ∧ x w = x base + d := by
  refine ⟨base + shift d, ?_, ?_, ?_, ?_⟩
  · intro i
    rw [Pi.add_apply, add_comm]
    exact neg_le_iff_add_nonneg.mp (abs_le.mp (small i)).1
  · simp [Pi.add_apply, Finset.sum_add_distrib, normalize, zero]
  · rw [map_add, same, add_zero]
  · rw [map_add, next]

/-- An unread position intervention with a common transition out of
    each position erases every subsequent difference at fixed law. -/
theorem unread {A B C : Type} (p : A → B) (after : A → C)
    (kernel : B → C) (factor : ∀ x, after x = kernel (p x))
    {x y : A} (equal : p x = p y) : after x = after y := by
  rw [factor, factor, equal]

/-- Calibration on individual preparations suffices for every repeatable
    mixture. The decoder needs only one home's histogram and fixed scores. -/
theorem local_forecast {J : Type} [Fintype J]
    (p : I → ℝ) (A : I → J → ℝ) (f : J → ℝ) (out : I → ℝ)
    (cal : ∀ i, ∑ j, A i j * f j = out i) :
    ∑ j, (∑ i, p i * A i j) * f j = ∑ i, p i * out i := by
  simp_rw [Finset.sum_mul, mul_assoc]
  rw [Finset.sum_comm]
  simp_rw [← Finset.mul_sum, cal]

/-- Signed triple of spatial steps, using the three measured components. -/
def triple (a b c : ℝ × ℝ × ℝ) : ℝ :=
  a.1 * (b.2.1*c.2.2-b.2.2*c.2.1) -
  a.2.1 * (b.1*c.2.2-b.2.2*c.1) +
  a.2.2 * (b.1*c.2.1-b.2.1*c.1)

/-- Expand the four consecutive increments along their equal time
    column. Taking differences removes any constant frame velocity. -/
theorem four_volume (a b c d drift : ℝ × ℝ × ℝ) (τ : ℝ) :
    τ * (triple b c d - triple a c d + triple a b d - triple a b c) =
      τ * triple ((b+drift)-(a+drift)) ((c+drift)-(b+drift))
        ((d+drift)-(c+drift)) := by
  simp only [add_sub_add_right_eq_sub, triple, Prod.fst_sub, Prod.snd_sub]
  ring

assert_no_sorry four_volume
assert_no_sorry local_forecast
assert_no_sorry telescope
assert_no_sorry slope
assert_no_sorry range
assert_no_sorry centred
assert_no_sorry reachable
assert_no_sorry unread

end ReciprocalSeamV4.CellSpace
