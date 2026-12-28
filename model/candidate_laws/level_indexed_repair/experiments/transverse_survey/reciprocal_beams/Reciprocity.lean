import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open scoped BigOperators

namespace OPH.ReciprocalBeams

/-- Two finite harmonic responses to individual injections satisfy reciprocity
when the interior balance matrix is symmetric and the counted boundary channels
use the same current unit. The two beam intensities may differ. -/
theorem bilateral_response {I : Type*} [Fintype I] [DecidableEq I]
    (L : I → I → ℝ) (symmetric : ∀ i j, L i j = L j i)
    (u v : I → ℝ) (a b : I) (s t : ℝ)
    (illuminateA : ∀ i, (∑ j, L i j * u j) = if i=a then s else 0)
    (illuminateB : ∀ i, (∑ j, L i j * v j) = if i=b then t else 0) :
    s * v a = t * u b := by
  have pairing : (∑ i, v i * ∑ j, L i j * u j) =
      ∑ i, u i * ∑ j, L i j * v j := by
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [symmetric j i]
    ring
  simp_rw [illuminateA, illuminateB, mul_ite, mul_zero] at pairing
  simpa [mul_comm] using pairing

/-- The two incomplete turns at a three-door home (one or two payments)
have the same absolute bound when a full turn contributes zero. -/
theorem two_door_error {x y z c : ℝ} (balance : x+y+z=0) (hz : |z| ≤ c) :
    |x+y| ≤ c := by
  have h : x+y = -z := by linarith
  simpa [h] using hz

/-- With matched incoming populations and one gain per ordered experiment,
pairs of resolved subpath fractions can be compared without those gains. -/
theorem fraction_gain {p n g : ℝ} (hg : g ≠ 0) : (g*p)/(g*n) = p/n := by
  rw [mul_div_mul_left _ _ hg]

/-- Allow a full tick of uncertainty on each local event. These two necessary
interval constraints eliminate both the relative rate and the clock origins. -/
theorem two_clock_floor {p q u v r e : ℝ} (hq : 0 ≤ q+1) (hv : 0 ≤ v-1)
    (high : p-1-e ≤ r*(q+1)) (low : r*(v-1) ≤ u+1+e) :
    (p-1)*(v-1)-(u+1)*(q+1) ≤ (q+v)*e := by
  have h₁ := mul_le_mul_of_nonneg_right high hv
  have h₂ := mul_le_mul_of_nonneg_right low hq
  nlinarith only [h₁,h₂]

end OPH.ReciprocalBeams
