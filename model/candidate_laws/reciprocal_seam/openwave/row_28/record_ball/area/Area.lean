import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A sign observed after opposite turns of two neighbouring colours.
The spectator sum can include both preparation partners. Factorization
is used only to identify the result with a determinant of local means.
No physical distance or geometry enters these statements.
-/
namespace ReciprocalSeam.RecordBall.Area
open Real
open scoped ComplexConjugate
set_option autoImplicit false

/-- Contribution to first-holder Z from the |12>, |21> amplitudes. -/
noncomputable def odd (c t : ℝ) (a b : ℂ) : ℝ :=
  Complex.normSq (c*a + Complex.I*t*b) - Complex.normSq (c*b + Complex.I*t*a)

/-- The even populations are unchanged by either turn. -/
theorem difference (c t : ℝ) (a b : ℂ) :
    odd c t a b - odd c (-t) a b = 8*c*t*(a * conj b).im := by
  simp only [odd, Complex.normSq_apply, Complex.add_re, Complex.add_im, Complex.mul_re,
    Complex.mul_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re,
    Complex.ofReal_im, Complex.I_re, Complex.I_im]
  ring

/-- Any spectator expansion, including correlated inputs. D is the
difference of the populations of |11> and |22>. -/
noncomputable def sign {ι : Type*} (s : Finset ι) (a b : ι → ℂ) (D h : ℝ) : ℝ :=
  D + ∑ i ∈ s, odd (cos (h/2)) (sin (h/2)) (a i) (b i)

theorem reversed {ι : Type*} (s : Finset ι) (a b : ι → ℂ) (D h : ℝ) :
    sign s a b D h - sign s a b D (-h) =
      4 * sin h * ∑ i ∈ s, (a i * conj (b i)).im := by
  rw [sign, sign, neg_div, Real.cos_neg, Real.sin_neg, add_sub_add_left_eq_sub,
    ← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  have e : 2 * sin (h/2) * cos (h/2) = sin h := by
    rw [← Real.sin_two_mul, mul_div_cancel₀ _ (two_ne_zero : (2:ℝ) ≠ 0)]
  rw [difference]
  linear_combination 4 * (a i * conj (b i)).im * e


/-- For separate pure arms even if each retained colour is entangled
with its own partner. The indices are the two discarded partners. -/
theorem factor {ι κ : Type*} (k : Finset ι) (j : Finset κ)
    (L₁ L₂ : ι → ℂ) (R₁ R₂ : κ → ℂ) :
    (∑ p ∈ k ×ˢ j, (L₁ p.1 * R₂ p.2) * conj (L₂ p.1 * R₁ p.2)) =
    (∑ m ∈ k, L₁ m * conj (L₂ m)) * (∑ n ∈ j, R₂ n * conj (R₁ n)) := by
  rw [Finset.sum_product, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro m _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro n _
  simp only [map_mul]
  ring

/-- For independent input arms the off-diagonal matrix entry
rho[12,21] factors into the two indicated one-site entries. -/
theorem product {ι : Type*} (s : Finset ι) (a b : ι → ℂ) (D h x y u v : ℝ)
    (independent : ∑ i ∈ s, a i * conj (b i) =
      ((x : ℂ) - Complex.I*y) / 2 * ((u : ℂ) + Complex.I*v) / 2) :
    sign s a b D h - sign s a b D (-h) = sin h * (x*v - y*u) := by
  rw [reversed, ← Complex.im_sum, independent]
  simp only [div_eq_mul_inv, Complex.mul_re, Complex.mul_im, Complex.sub_re,
    Complex.add_re, Complex.sub_im, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im,
    Complex.I_re, Complex.I_im]
  norm_num
  ring

/-- Three held reference contrasts give the components of each vector.
In these coordinates the trace also detects unequal or tilted arms. -/
theorem traceGap (x y z u v w : ℝ) :
    (x^2+y^2+z^2 + (u^2+v^2+w^2))^2 -
    4*((x*v-y*u)^2 + (y*w-z*v)^2 + (z*u-x*w)^2) =
    (x^2+y^2+z^2 - (u^2+v^2+w^2))^2 + 4*(x*u+y*v+z*w)^2 := by
  ring

/-- X and Y arms at the same exposure, quarter-turn analysis. -/
theorem area (s : ℝ) :
    sin (Real.pi/2) * (cos s * cos s - 0*0) = (1 + cos (2*s))/2 := by
  rw [Real.sin_pi_div_two, Real.cos_two_mul]
  ring

/-- The per-direction trace equals the oriented area in the main run. -/
theorem trace (s : ℝ) :
    cos s ^ 2 + cos s ^ 2 = 1 + cos (2*s) := by
  rw [Real.cos_two_mul]
  ring

theorem doubling (s : ℝ) :
    2 - (1 + cos (2*(2*s))) ≤ 4 * (2 - (1 + cos (2*s))) := by
  rw [Real.cos_two_mul (2*s)]
  linarith only [sq_nonneg (1 - cos (2*s))]

theorem drop : 1 + cos (2*(Real.pi/2)) < 1 + cos (2*0) := by
  rw [mul_div_cancel₀ _ (two_ne_zero : (2:ℝ) ≠ 0), Real.cos_pi, mul_zero, Real.cos_zero]
  norm_num

assert_no_sorry difference
assert_no_sorry reversed
assert_no_sorry factor
assert_no_sorry product
assert_no_sorry traceGap
assert_no_sorry area
assert_no_sorry trace
assert_no_sorry doubling
assert_no_sorry drop
end ReciprocalSeam.RecordBall.Area
