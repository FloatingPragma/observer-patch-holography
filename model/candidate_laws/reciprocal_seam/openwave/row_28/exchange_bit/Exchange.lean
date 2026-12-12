import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Scalar inferences for two coherently assigned excursions. The Weyl
relation and the centered Cauchy bounds are derived in the experiment note. -/
namespace ReciprocalSeam.ExchangeBit

/-- The phase comes from a signed difference of the two returned readings. -/
theorem phase {r₁ r₂ : ℝ} (one : r₁ = 5/2) (two : r₂ = 17/9) :
    3*(r₂-r₁)/(3*18) = -11/324 := by
  rw [one,two]
  norm_num

/-- L is the squared retained norm after the first bright sign. p,q are
the two unconditional lost norms. u and v are the absolute first moments
of the two relative translations on that intermediate vector (unit norm). -/
theorem pair_bound {L p q u v w : ℝ}
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu' : u ≤ 1) (hv' : v ≤ 1) (mass : L+p^2=1)
    (first : L*(1-u) ≤ 2*p^2) (second : L*(1-v) ≤ 2*q^2)
    (phase_floor : 3/100 ≤ w)
    (commutation : w*L*(u*v) ≤ 4*p*q) :
    L-q^2 ≤ 206/209 := by
  by_cases h : 0 ≤ L
  · have uv := mul_nonneg h (mul_nonneg (sub_nonneg.mpr hu') (sub_nonneg.mpr hv'))
    have bound : (3/100)*L*(u*v) ≤ 4*p*q := by
      exact (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right phase_floor h)
        (mul_nonneg hu hv)).trans commutation
    nlinarith only [first,second,uv,bound,mass,sq_nonneg p,sq_nonneg q,sq_nonneg (p-q)]
  · nlinarith only [h,sq_nonneg q]

/-- Conditional survival multiplies even when the feedback history
changes all subsequent success probabilities. -/
theorem waiting (r : ℕ → ℝ) (initial : r 0 = 1)
    (step : ∀ i, r (i+1) ≤ r i * (206/209)) (n : ℕ) :
    r n ≤ (206/209)^n := by
  induction n with
  | zero => simp [initial]
  | succ k ih =>
    rw [pow_succ]
    exact (step k).trans (mul_le_mul_of_nonneg_right ih (by norm_num))

/-- The first six signs forbid 99% reliability on either single output.
The probability assumptions concern only vacuum projections, first hits
and occupation moments, not a discrimination error. -/
theorem single_copy {m h p root : ℝ}
    (lo : 7/400 ≤ m) (hi : m ≤ 1/24) (hit : 3*m-27*m^2 ≤ h)
    (vacuum : (3/8)*(h-91*m^2/8) ≤ p)
    (sq : root^2 = h)
    (detector : p ≤ (0.102+0.1*root)^2) : False := by
  have h₁ : p ≤ 0.012444 + 0.061*h := by
    nlinarith only [sq,detector,sq_nonneg (root-0.2)]
  have interval := mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi)
  nlinarith only [h₁,hit,vacuum,interval,lo,hi]

assert_no_sorry phase
assert_no_sorry pair_bound
assert_no_sorry waiting
assert_no_sorry single_copy
end ReciprocalSeam.ExchangeBit
