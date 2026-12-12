import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-!
Natural units. Thermal pricing, a finite entropy allowance and radial
resolution are hypotheses. The proper-ball and horizon observers have
different modular kernels even for the same nonnegative mass.
-/

set_option autoImplicit false

namespace HorizonScale

open Finset

/-- The positive response of an ordinary proper ball cannot equal the
entropy magnitude of a de Sitter horizon for a common positive deposit. -/
theorem two_apertures {I : Type*} [Fintype I] (d m : I → ℝ) (π R r j S : ℝ)
    (hp : 0 < π) (hR : 0 < R) (small : r < R) (positive : 0 < S)
    (mass : ∀ i, 0 ≤ m i) (kernel : ∀ i, d i ≤ r / 2)
    (patch : j = 2 * π * ∑ i, d i * m i)
    (horizon : S = 2 * π * R * ∑ i, m i) :
    2 * R * j ≤ r * S ∧ j < S := by
  have w : (∑ i, d i * m i) ≤ (r / 2) * ∑ i, m i := by
    rw [mul_sum]
    exact sum_le_sum (fun i _ => mul_le_mul_of_nonneg_right (kernel i) (mass i))
  have bound : 2 * R * j ≤ r * S := by
    rw [patch, horizon]
    linear_combination 4 * R * π * w
  refine ⟨bound, ?_⟩
  by_contra! wrong
  nlinarith [mul_le_mul_of_nonneg_left wrong hR.le,
    mul_lt_mul_of_pos_right small positive]

/-- One cut. b is ln 2, h the charged entropy per independent score in
nats, N their count and v their variance in bits squared. w is the
squared mass assigned to the signed response under the tested price. -/
theorem one_cut (τ b N v h M w : ℝ)
    (cost : 0 < τ) (hv : 0 ≤ v) (hh : 0 < h)
    (budget : N * h ≤ τ * M)
    (response : τ^2 * w ≤ b^2 * N * v) :
    τ * w * h ≤ b^2 * v * M := by
  apply (mul_le_mul_iff_right₀ cost).mp
  linear_combination h * response + b^2 * v * budget

/-- Eliminate the measured area price with the same ordinary coupling.
The resolution premise is a lower bound on the area needed to distinguish
a fair binary verdict in a ball of radius at most one spacing. -/
theorem scale (π R G η b n v h M w : ℝ)
    (hp : 0 < π) (hR : 0 < R) (hg : 0 < G) (hb : 0 < b)
    (hh : 0 < h) (hw : 0 ≤ w)
    (calibration : 4 * G * η = 1)
    (resolution : b * n^2 ≤ 4 * π * η)
    (amplitude : (2*π*R) * w * h ≤ b^2 * v * M) :
    2 * R * h * G * n^2 * w ≤ b * v * M := by
  apply (mul_le_mul_iff_right₀ (show 0 < π * b by positivity)).mp
  have hη : 0 < η := by
    by_contra! z
    nlinarith [mul_nonpos_of_nonneg_of_nonpos hg.le z]
  calc
    _ = G * (b*n^2) * ((2*π*R) * w * h) := by ring
    _ ≤ G * (4*π*η) * ((2*π*R) * w * h) := by
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left resolution hg.le) (by positivity)
    _ ≤ G * (4*π*η) * (b^2 * v * M) := by
      exact mul_le_mul_of_nonneg_left amplitude (by positivity)
    _ = π * b * (b * v * M) := by
      linear_combination (π * b^2 * v * M) * calibration

/-- Free active locations. A fair nonzero sign has magnitude one quarter
of a bit, so charging only the sign costs 16 b v nats per score. -/
theorem sign_only (b h R v a : ℝ) (hh : 0 < h)
    (cap : 2 * R * h * a ≤ b * v) (sign : 16 * b * v ≤ h) :
    32 * R * a ≤ 1 := by
  apply (mul_le_mul_iff_right₀ hh).mp
  linear_combination 16 * cap + sign

/-- A unit positive spherical shell beyond the aperture contributes
to differential surface density with the opposite sign to a point mass.
u is the cosine of the limiting polar angle of the projected cap. -/
theorem external_shell (u : ℝ) (hu : 0 < u) :
    1 - u - (1 - u^2) / (2*u) ≤ 0 := by
  field_simp
  nlinarith [sq_nonneg (1-u)]

assert_no_sorry two_apertures
assert_no_sorry one_cut
assert_no_sorry scale
assert_no_sorry sign_only
assert_no_sorry external_shell
#print axioms two_apertures
#print axioms one_cut
#print axioms scale
#print axioms sign_only
#print axioms external_shell

end HorizonScale
