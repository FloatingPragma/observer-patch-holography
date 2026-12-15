import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite weighted identities for a squeeze with amplitude u = exp(t) − 1.
The array c represents the real covariance of each sample with X.
The uncertainty bound, cap Green identity without a rim term, and physical
entropy and area laws are premises. No finite canonical commutation relation
or physical implementation is asserted. -/

namespace ReciprocalSeam.SqueezeCap

noncomputable section

variable {n : ℕ} (w f c : Fin n → ℝ)

def moment : ℝ := ∑ i, w i * f i * c i

def variation (u : ℝ) : ℝ :=
  ∑ i, w i * (2*u*f i*c i + u^2*(f i)^2*moment w f c)

def tangent (i : Fin n) : ℝ := 2*f i*c i

theorem finite_change (hn : ∑ i, w i * (f i)^2 = 1) (u : ℝ) :
    variation w f c u = (2*u + u^2) * moment w f c := by
  have he (i : Fin n) :
      w i * (2*u*f i*c i + u^2*(f i)^2*moment w f c) =
        (w i * f i * c i) * (2*u) + (w i * (f i)^2) * (u^2 * moment w f c) := by
    ring
  simp only [variation, he, Finset.sum_add_distrib, ← Finset.sum_mul, hn, one_mul]
  unfold moment
  ring

theorem change_rate (hn : ∑ i, w i * (f i)^2 = 1) :
    HasDerivAt (variation w f c) (2 * moment w f c) 0 := by
  rw [funext (finite_change w f c hn)]
  have h := hasDerivAt_id' (0 : ℝ)
  have hh := ((h.const_mul (2 : ℝ)).add (h.mul h)).mul_const (moment w f c)
  simp only [mul_one, mul_zero, add_zero] at hh
  simp only [sq]
  exact hh

theorem weighted_tangent :
    (∑ i, w i * tangent f c i) = 2 * moment w f c := by
  unfold tangent moment
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem uncertainty {X₂ P₂ : ℝ} (hp : 0 < P₂) (hu : 1 ≤ 4*X₂*P₂) :
    0 < X₂ := by
  by_contra! h
  linarith [mul_nonpos_of_nonpos_of_nonneg h hp.le]

/-- Two eigenvalues x,y of A on the unit three-sphere. On this matrix
entry write F = k + j for its constant and degree-one parts. The hypotheses
encode the diagonal and adjacent-degree selection rules respectively.
The spherical Laplacian contributes −3j/6 to D. -/
theorem adjacent_block {x y k j : ℝ} (constant : k = 0 ∨ x = y)
    (adjacent : j = 0 ∨ x = y+1 ∨ y = x+1) :
    (x^2+y^2)/2 * (k+j) - 3*j/6 = x * (k+j) * y := by
  have hc : (x-y)^2 * k = 0 := by
    rcases constant with rfl | rfl <;> ring
  have hd : (x-y)^2 * j = j := by
    rcases adjacent with rfl | rfl | rfl <;> ring
  linarith only [hc, hd]

/-- For the volume quadrature w and areal radius a, q is the reference
lapse, b its rim value, and L is the spatial Laplacian of the tangent. -/
def extra (q U L : Fin n → ℝ) (a b : ℝ) : ℝ :=
  ∑ i, w i * ((q i - b)/a) * (-3 * U i - L i)

theorem cap_integral (q U L : Fin n → ℝ) (a b : ℝ)
    (green : (∑ i, w i * ((q i - b)/a) * L i) =
       ∑ i, w i * (-3 * q i/a) * U i) :
    extra w q U L a b = (3*b/a) * ∑ i, w i * U i := by
  have he (i : Fin n) : w i * ((q i - b)/a) * (-3 * U i - L i) =
      (3*b/a) * (w i * U i) + w i * (-3 * q i/a) * U i -
        w i * ((q i - b)/a) * L i := by
    simp only [div_eq_mul_inv]
    ring
  simp only [extra, he, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    green, add_sub_cancel_right, Finset.mul_sum]

/-- S is the proposed fixed-volume total, including vacuum subtraction.
The first derivative hypothesis includes the absence of other terms. -/
theorem selection {p a b X₂ H coupling : ℝ} (hp : 0 < p)
    (ha : 0 < a) (hb : 0 < b) (hx : 0 < X₂)
    (hH : H = (3*b/a) * (2*X₂)) {S : ℝ → ℝ}
    (derivative : HasDerivAt S (-2*p*coupling*H) 0)
    (maximum : IsLocalMax S 0) : coupling = 0 := by
  have hz := maximum.hasDerivAt_eq_zero derivative
  rw [hH] at hz
  have he : (-2*p*((3*b/a)*(2*X₂))) * coupling = 0 := by
    rw [← hz]
    ring
  exact (mul_eq_zero.mp he).resolve_left (by
    have : 0 < 2*p*((3*b/a)*(2*X₂)) := by positivity
    linarith)

assert_no_sorry finite_change
assert_no_sorry change_rate
assert_no_sorry weighted_tangent
assert_no_sorry uncertainty
assert_no_sorry adjacent_block
assert_no_sorry cap_integral
assert_no_sorry selection

end
end ReciprocalSeam.SqueezeCap
