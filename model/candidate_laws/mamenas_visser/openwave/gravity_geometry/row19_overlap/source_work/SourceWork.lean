import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MV.SourceWork
open Matrix

/-- Sum of both unnormalized Lüders branches. Scale each observable by 1/4
for S± = (1±F)/2. This leaves the average of the retained and swapped input. -/
theorem symmetrized_contact {R : Type*} [Ring R] (F X : R) :
    (1+F)*X*(1+F) + (1-F)*X*(1-F) = 2*(X+F*X*F) := by noncomm_ring

/-- Complete one-port heat meter on an input whose directional density is p
and a receiver in the ordinary ground. Heat is priced in measured gap units. -/
theorem retained_first_moment (p₀ p₁ p₂ : ℝ) (normalized : p₀+p₁+p₂=1) :
    2*(0*((1+p₀)/2)+1*(p₁/2)+2*(p₂/2))-1 = p₂-p₀ := by linarith

/-- A finite collection of calibrated ordinary seam directions and a measured
left inverse determine the spin vector on the same transported stock. -/
theorem recover_directions {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι]
    (L : Matrix ι κ ℝ) (N : Matrix κ ι ℝ) (h : L*N=1) (s : ι → ℝ) :
    L.mulVec (N.mulVec s) = s := by rw [Matrix.mulVec_mulVec, h, Matrix.one_mulVec]

/-- Cartesian spin of a complex vector x+i y, with h=|(x+i y)^T(x+i y)|².
The observed squared directional moments sum with h to 1 on normalized input. -/
theorem heat_marker_identity (a b c u v w : ℝ) :
    ((a^2+b^2+c^2-u^2-v^2-w^2)^2+4*(a*u+b*v+c*w)^2) +
      ((2*(b*w-c*v))^2+(2*(c*u-a*w))^2+(2*(a*v-b*u))^2) =
      (a^2+b^2+c^2+u^2+v^2+w^2)^2 := by ring

/-- On two separately enrolled heat banks the expectation of a product is the
product of the two finite marginal expectations. -/
theorem independent_bank_product {ι κ : Type*} [Fintype ι] [Fintype κ]
    (p x : ι → ℝ) (q y : κ → ℝ) :
    (∑ i, ∑ j, (p i * q j) * (x i*y j)) = (∑ i, p i*x i)*(∑ j, q j*y j) := by
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i hi
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j hj
  ring

/-- The two original one-gap calorimeters give one joint deposit in four
on a double-middle word. Its overlap transfer has the same independent price. -/
theorem double_receipt (pLow pHigh gamma : ℝ) :
    -gamma*pHigh-(-gamma*pLow) = 4*gamma*(pLow*(1/2)*(1/2)-pHigh*(1/2)*(1/2)) := by ring

/-- The switch varies the overlap specimen seen by one ranging reader. -/
theorem range_scaling {p κ : ℝ} (hp : p≠0) (hk : κ≠0) :
    1/(2*(p/κ)) = κ*(1/(2*p)) := by field_simp

/-- One common nonzero length cannot have both measured scale factors. -/
theorem independent_ruler {d κ : ℝ} (hd : 0<d) (hk : κ≠1) :
    ¬ ∃ s : ℝ, s*d=κ*d ∧ s*d=d := by
  rintro ⟨s,h,k⟩
  apply hk
  have hz : (κ-1)*d=0 := by
    calc
      _ = κ*d-d := by ring
      _ = 0 := by linarith
  have : κ-1=0 := (mul_eq_zero.mp hz).resolve_right hd.ne'
  linarith

/-- A physically unchanged source conditional on either switch disposition
has the same measured heat at every switch probability. -/
theorem unaffected_heat (r e : ℝ) : (1-r)*e+r*e=e := by ring

/-- Holding the two one-port distributions fixes every independently measured
additive function of their complete local records. These four numbers can be
expectations conditional on their local source words, after any local channel. -/
theorem additive_source_response (t a b c d : ℝ) :
    t*((a+c)-(a+d)-(b+c)+(b+d))=0 := by ring

/-- The same ordinary battery price produces opposite genuine mean deliveries
under the two different, registered, joint connections. -/
theorem opposite_paid_connections {gap t : ℝ} (h : 0<gap) (ht : 0<t) :
    0 < t*(0-0-0+3*gap/2) ∧ t*(0-0-gap+0) < 0 := by
  constructor <;> nlinarith [mul_pos h ht]

assert_no_sorry additive_source_response
assert_no_sorry opposite_paid_connections
assert_no_sorry symmetrized_contact
assert_no_sorry retained_first_moment
assert_no_sorry recover_directions
assert_no_sorry heat_marker_identity
assert_no_sorry independent_bank_product
assert_no_sorry double_receipt
assert_no_sorry range_scaling
assert_no_sorry independent_ruler
assert_no_sorry unaffected_heat
end MV.SourceWork
