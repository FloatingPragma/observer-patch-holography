import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite conditional bound for the phase comparison in orbit.py.
One position is drawn uniformly from a nonempty cyclic orbit. Its positive
sign probability is within ε of a + b x + c y. The same disk point (x,y)
applies at every position. The weights can be any fixed functions of position.
The table, uniform assignment, probability errors, numerical allowance and
conditional factorization across releases are hypotheses of the application.
-/

namespace Thread.Orbit

open Finset

/-- Support of a linear functional on the unit disk. -/
theorem disk (u v x y : ℝ) (h : x^2 + y^2 ≤ 1) :
    u*x + v*y ≤ Real.sqrt (u^2 + v^2) := by
  apply Real.le_sqrt_of_sq_le
  have h₁ := mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ u^2 + v^2)
  nlinarith [sq_nonneg (u*y - v*x)]

variable {I : Type*} (s : Finset I)

noncomputable def mean (f : I → ℝ) : ℝ := (s.card : ℝ)⁻¹ * ∑ i ∈ s, f i

variable (a b c lo hi p : I → ℝ) (ε : ℝ)

/-- The normalization in orbit.py. The final ε pays for an underestimate
of the scalar normalizer in addition to the per-position probability errors. -/
noncomputable def upper : ℝ :=
  mean s (fun i => lo i + (hi i - lo i) * a i) +
  Real.sqrt ((mean s (fun i => (hi i - lo i) * b i))^2 +
             (mean s (fun i => (hi i - lo i) * c i))^2) +
  ε * (1 + mean s (fun i => |hi i - lo i|))

theorem raw_bound (x y : ℝ) (h : x^2 + y^2 ≤ 1)
    (error : ∀ i ∈ s, |p i - (a i + b i*x + c i*y)| ≤ ε) :
    mean s (fun i => (1-p i)*lo i + p i*hi i) + ε ≤ upper s a b c lo hi ε := by
  have bound : mean s (fun i => (1-p i)*lo i + p i*hi i) ≤
      mean s (fun i => lo i + (hi i - lo i)*a i + (hi i - lo i)*b i*x +
        (hi i - lo i)*c i*y + |hi i - lo i| * ε) := by
    unfold mean
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply sum_le_sum
    intro i hi'
    have hz := (le_abs_self ((hi i-lo i) * (p i-(a i+b i*x+c i*y))))
    rw [abs_mul] at hz
    linarith only [hz, mul_le_mul_of_nonneg_left (error i hi') (abs_nonneg (hi i-lo i))]
  have support := disk (mean s (fun i => (hi i-lo i)*b i))
    (mean s (fun i => (hi i-lo i)*c i)) x y h
  unfold upper
  unfold mean at *
  simp only [sum_add_distrib, ← sum_mul] at bound support ⊢
  linarith only [bound, support]

/-- The conditional mean of the two normalized outcome weights is at most one.
The chosen denominator may undershoot the exact padded bound by at most ε. -/
theorem normalized (x y d : ℝ) (hd : 0 < d) (h : x^2 + y^2 ≤ 1)
    (error : ∀ i ∈ s, |p i - (a i + b i*x + c i*y)| ≤ ε)
    (budget : upper s a b c lo hi ε ≤ d + ε) :
    mean s (fun i => (1-p i)*(lo i/d) + p i*(hi i/d)) ≤ 1 := by
  have hr := raw_bound s a b c lo hi p ε x y h error
  have hraw : mean s (fun i => (1-p i)*lo i + p i*hi i) ≤ d := by linarith
  unfold mean at hraw ⊢
  simp only [div_eq_mul_inv, ← mul_assoc, ← add_mul, ← sum_mul]
  simpa only [div_eq_mul_inv] using (div_le_one hd).mpr hraw

/-- A finite mixture of factored conditional means preserves the bound.
This requires a common mixing law independent of the actual assignments. -/
theorem mixture {J : Type*} (latent : Finset J) (mass : J → ℝ) (m : J → I → ℝ)
    (hm : ∀ j ∈ latent, 0 ≤ mass j) (unit : ∑ j ∈ latent, mass j = 1)
    (bounds : ∀ j ∈ latent, ∀ i ∈ s, m j i ∈ Set.Icc (0 : ℝ) 1) :
    ∑ j ∈ latent, mass j * (∏ i ∈ s, m j i) ≤ 1 := by
  rw [← unit]
  apply sum_le_sum
  intro j hj
  exact mul_le_of_le_one_right (hm j hj)
    (prod_le_one (fun i hi' => (bounds j hj i hi').1) (fun i hi' => (bounds j hj i hi').2))

assert_no_sorry disk
assert_no_sorry raw_bound
assert_no_sorry normalized
assert_no_sorry mixture

#print axioms disk
#print axioms raw_bound
#print axioms normalized
#print axioms mixture

end Thread.Orbit
