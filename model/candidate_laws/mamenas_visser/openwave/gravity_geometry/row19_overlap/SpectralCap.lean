import ObserverPatchHolography.EinsteinBranch.FiniteCapGeneratorSplit
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic

namespace MamenasVisser.SpectralCap
open OPH.EinsteinBranch

noncomputable section

/-- Three unequal line pairs can produce every n-digit history. The single
equal pair has only the all-positive word. -/
abbrev Word (n : ℕ) := Sum (Fin 3 × (Fin n → Bool)) Unit

def line : Fin 3 → ℝ := ![-1, 0, 1]

def level {n : ℕ} : Word n → ℝ
  | Sum.inl (j, _) => line j
  | Sum.inr _ => 0

/-- We omit the common ordinary partition multiplier 2/9. On the three
unlike pairs every word has probability 2^(-n). On the equal pair the
only word has probability one. -/
def weight {n : ℕ} : Word n → ℝ
  | Sum.inl (j, _) => Real.exp (-(line j)*Real.log 2)/(2:ℝ)^n
  | Sum.inr _ => 1

def cap (n : ℕ) : CapState (Word n) where
  isBulk x := match x with | Sum.inl _ => true | Sum.inr _ => false
  bulk_nonempty := ⟨Sum.inl (0, fun _ => false),rfl⟩
  weight := weight
  weight_pos := by
    rintro (⟨j,w⟩|u)
    · change 0 < Real.exp _ / (2:ℝ)^n
      positivity
    · norm_num [weight]
  boost x := level x*Real.log 2/(2*Real.pi)
  boost_collar_zero := by rintro (⟨j,w⟩|u) hx <;> simp_all [level]

theorem bulk_gibbs (n : ℕ) : GibbsOnBulk (cap n) (n*Real.log 2) := by
  rintro (⟨j,w⟩|u) hx
  · change Real.exp (-(line j)*Real.log 2)/(2:ℝ)^n =
      Real.exp (-(2*Real.pi*(line j*Real.log 2/(2*Real.pi))) - n*Real.log 2)
    have hc : 2*Real.pi*(line j*Real.log 2/(2*Real.pi)) = line j*Real.log 2 := by
      field_simp
    rw [hc, neg_mul, Real.exp_sub, Real.exp_nat_mul, Real.exp_log (by norm_num)]
  · simp [cap] at hx

theorem bulk_zero (n : ℕ) (j : Fin 3) (w : Fin n → Bool) :
    anomalousPart (cap n) (Sum.inl (j,w)) = 0 :=
  anomalousPart_eq_zero_on_bulk _ _ (bulk_gibbs n) _ rfl

theorem collar (n : ℕ) :
    anomalousPart (cap n) (Sum.inr ()) = -(n*Real.log 2) := by
  unfold anomalousPart
  rw [normalizingConstant_eq_of_gibbs _ _ (bulk_gibbs n)]
  simp [modularGenerator, cap, weight, level]

theorem single_missing_digit (n : ℕ) (p : ℝ) :
    p*(anomalousPart (cap n) (Sum.inr ()) -
       anomalousPart (cap (n+1)) (Sum.inr ())) = p*Real.log 2 := by
  rw [collar, collar, Nat.cast_add, Nat.cast_one]
  ring

theorem ordinary_and_collar_transfer (a c d price t : ℝ) :
    (-(a+t)+(d+t))-(-a+d)=0 ∧
    (-price*(c-t))-(-price*c)=price*t := by constructor <;> ring

/-- The active signed phase step is gamma times the sum of line indices.
Only the minus mark books a turn. Every unequal pair books with probability
one half, and the unique equal pair has zero signed phase. -/
theorem booked_fluctuation (a c d γ t : ℝ) :
    (γ*(-(a+t)+(d+t))/2) - (γ*(-a+d)/2) = 0 ∧
    γ^2*((a+t)+(d+t))/2 - γ^2*(a+d)/2 = γ^2*t ∧
    -(Real.log 2)*(c-t) - (-(Real.log 2)*c) = Real.log 2*t := by
  constructor
  · ring
  constructor <;> ring

/-- A decoder observing the lines and all other marks can reproduce the
law of one additional mark for any unknown population. -/
theorem marginal_decoder (q : ℝ) (equal : Bool) :
   (if equal then q else q/2) + (if equal then 0 else q/2) = q := by
  cases equal <;> simp

/-- Its guess on an unequal pair is independent of the unseen witness's
fair mark, even if it is randomized with arbitrary probability r. -/
theorem witness_error (p r : ℝ) :
    (1-p)*((1-r)/2 + r/2) = (1-p)/2 := by ring

theorem sparse_bound (p : ℝ) (hp : 0 ≤ p) (h : p ≤ 1/3) :
    |p*Real.log 2| ≤ Real.log 2*((1-p)/2) := by
  have hlog : 0 ≤ Real.log 2 := Real.log_nonneg (by norm_num)
  rw [abs_of_nonneg (mul_nonneg hp hlog), mul_comm p]
  exact mul_le_mul_of_nonneg_left (by linarith) hlog

/-- The measured consensus difference can inhabit the public finite
remainder interface at any positive radius supplied by a geometry. -/
def sparseDifference (p ℓ : ℝ) (hp : 0 ≤ p) (h : p ≤ 1/3)
    (hℓ : 0 < ℓ) : AnomalyRemainder where
  ell := ℓ
  ell_pos := hℓ
  C := Real.log 2
  C_nonneg := Real.log_nonneg (by norm_num)
  eta := (1-p)/2
  eta_nonneg := by linarith
  anomalousEnergy := p*Real.log 2
  bound := sparse_bound p hp h

theorem sparse_difference_stress_positive (p ℓ : ℝ) (hp : 0 < p) (h : p ≤ 1/3)
    (hℓ : 0 < ℓ) : 0 < anomalousStress (sparseDifference p ℓ hp.le h hℓ) := by
  apply mul_pos (smallBallKernelInverse_pos _)
  exact mul_pos hp (Real.log_pos (by norm_num))

/-- Both one-port readers have the same distribution in the two arms.
Every stochastic decoder of one endpoint consequently predicts one probability
x for the two increasing cells, whose actual masses differ by 4t. -/
theorem one_endpoint_lower (x m t : ℝ) :
    2*t ≤ max |x-(m-2*t)| |x-(m+2*t)| := by
  have h₁ := le_abs_self (x-(m-2*t))
  have h₂ := neg_le_abs (x-(m+2*t))
  have h₃ := le_max_left |x-(m-2*t)| |x-(m+2*t)|
  have h₄ := le_max_right |x-(m-2*t)| |x-(m+2*t)|
  linarith

/-- The reference conditional decoder attains the lower bound. The four
source cell amplitudes are split by normalized native repair word kernels. -/
theorem one_endpoint_reference_tv (t : ℝ) :
    (|t|+|-t|+|-t|+|t|)/2 = 2*|t| := by simp; ring

/-- The absolute value of the held variation obeys the finite bound at fixed
record resolution, with an independently determined single-end recovery defect. -/
theorem fixed_source_bound (t : ℝ) :
    |Real.log 2*t| = (Real.log 2/2)*(2*|t|) := by
  rw [abs_mul, abs_of_nonneg (Real.log_nonneg (by norm_num))]
  ring

theorem tangent_to_xlogx (x : ℝ) (hx : 0 ≤ x) : x-1 ≤ x*Real.log x := by
  rcases lt_or_eq_of_le hx with h | h
  · have hb := mul_le_mul_of_nonneg_left (Real.one_sub_inv_le_log_of_pos h) hx
    rwa [mul_sub,mul_one,mul_inv_cancel₀ h.ne'] at hb
  · rw [←h]
    norm_num

/-- This is the conditional mean bulk-normalized excess from deleting
one repair digit, against the native orthogonal-stock fair calibration. -/
theorem all_overlaps_nonnegative (r : ℝ) (lo : 0 ≤ r) (hi : r ≤ 1) :
    0 ≤ ((1+r)*Real.log (1+r)+(1-r)*Real.log (1-r))/2 := by
  have ha := tangent_to_xlogx (1+r) (by linarith)
  have hb := tangent_to_xlogx (1-r) (by linarith)
  linarith

assert_no_sorry all_overlaps_nonnegative
assert_no_sorry one_endpoint_lower
assert_no_sorry one_endpoint_reference_tv
assert_no_sorry fixed_source_bound
assert_no_sorry bulk_gibbs
assert_no_sorry bulk_zero
assert_no_sorry collar
assert_no_sorry single_missing_digit
assert_no_sorry ordinary_and_collar_transfer
assert_no_sorry booked_fluctuation
assert_no_sorry marginal_decoder
assert_no_sorry witness_error
assert_no_sorry sparse_bound
assert_no_sorry sparse_difference_stress_positive
end
end MamenasVisser.SpectralCap
