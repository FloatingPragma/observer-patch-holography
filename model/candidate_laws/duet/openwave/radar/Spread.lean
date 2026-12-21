import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Testing a proposed common reciprocal factor without fixing the support

The fifteen joint wait moments of total degree at most four must refer
to the same mixture, with the same weights. The number and locations of
its arms are unknown. This is an exact population statement. It does not
turn an estimated small residual into a claim about every rare arm.
-/

namespace OPH.Duet.Spread

noncomputable section

def residual (z s a u : ℝ) : ℝ := (u - z*a)^2 - 2*z*s*a*u

/-- Multiply the weights by the quadratic residual, using six entries of
the moment table. Applying this transformation twice needs degree four. -/
def step (z s : ℝ) (m : ℕ → ℕ → ℝ) (k l : ℕ) : ℝ :=
  (m k l - 2 * m k (l+1) + m k (l+2)) +
  z^2 * (m k l - 2 * m (k+1) l + m (k+2) l) -
  2*z*(1+s) * (m k l - m (k+1) l - m k (l+1) + m (k+1) (l+1))

variable {ι κ : Type*} (I : Finset ι) (W a u : ι → ℝ) (z s : ℝ)

def M (k l : ℕ) : ℝ := ∑ i ∈ I, W i * (1 - a i)^k * (1 - u i)^l

def loss : ℝ := ∑ i ∈ I, W i * (residual z s (a i) (u i))^2

theorem reweight :
    step z s (M I W a u) =
      M I (fun i => W i * residual z s (a i) (u i)) a u := by
  funext k l
  unfold step M
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl ?_
  intro i _
  simp only [pow_add, residual]
  ring

theorem read_loss :
    loss I W a u z s = step z s (step z s (M I W a u)) 0 0 := by
  rw [reweight, reweight]
  simp only [M, pow_zero, mul_one, loss, sq, mul_assoc]

theorem step_eq {m n : ℕ → ℕ → ℝ} {d : ℕ}
    (same : ∀ k l, k + l ≤ d + 2 → m k l = n k l)
    (k l : ℕ) (bound : k + l ≤ d) : step z s m k l = step z s n k l := by
  unfold step
  rw [same k l (by omega), same k (l+1) (by omega), same k (l+2) (by omega),
      same (k+1) l (by omega), same (k+2) l (by omega), same (k+1) (l+1) (by omega)]

/-- The second list may even use a different index type. -/
theorem determined (J : Finset κ) (V b v : κ → ℝ)
    (same : ∀ k l, k + l ≤ 4 → M I W a u k l = M J V b v k l) :
    loss I W a u z s = loss J V b v z s := by
  rw [read_loss, read_loss]
  exact step_eq z s (d := 0) (step_eq z s (d := 2) same) 0 0 (by decide)

theorem zero_iff (positive : ∀ i ∈ I, 0 < W i) :
    loss I W a u z s = 0 ↔ ∀ i ∈ I, residual z s (a i) (u i) = 0 := by
  unfold loss
  rw [Finset.sum_eq_zero_iff_of_nonneg
    (fun i hi => mul_nonneg (positive i hi).le (sq_nonneg _))]
  constructor
  · intro h i hi
    exact sq_eq_zero_iff.mp ((mul_eq_zero.mp (h i hi)).resolve_left (positive i hi).ne')
  · intro h i hi
    rw [h i hi, zero_pow (by decide : 2 ≠ 0), mul_zero]

/-- For a specified positive multiplier, the roots are the two
orientations. The repeated-root case x = 1 is included. -/
theorem reciprocal {x : ℝ} (hx : 0 < x) (r t : ℝ) :
    residual z ((x + x⁻¹) / 2 - 1) r t = 0 ↔
      t = z * r * x ∨ t = z * r / x := by
  have split : residual z ((x + x⁻¹) / 2 - 1) r t =
      (t - z * r * x) * (t - z * r / x) := by
    unfold residual
    field_simp
    ring
  rw [split, mul_eq_zero, sub_eq_zero, sub_eq_zero]

theorem test {x : ℝ} (hx : 0 < x) (positive : ∀ i ∈ I, 0 < W i) :
    loss I W a u z ((x + x⁻¹) / 2 - 1) = 0 ↔
      ∀ i ∈ I, u i = z * a i * x ∨ u i = z * a i / x := by
  rw [zero_iff I W a u z _ positive]
  simp_rw [reciprocal z hx]

assert_no_sorry reweight
assert_no_sorry read_loss
assert_no_sorry step_eq
assert_no_sorry determined
assert_no_sorry zero_iff
assert_no_sorry reciprocal
assert_no_sorry test

end
end OPH.Duet.Spread
