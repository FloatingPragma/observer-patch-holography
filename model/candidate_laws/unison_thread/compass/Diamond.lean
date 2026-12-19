import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite algebra for a proposed harmonic extension. The angular spectrum, radial
integrals, powers, mode costs and measurement errors enter from outside.
The last two bounds have separate hypotheses for the first law, fixed-volume
stationarity and the area expansion. They do not establish those hypotheses.
-/

namespace Thread.Diamond

open Finset

noncomputable def transfer (ν : ℝ) : ℝ := 5 * (ν + 1) / (2 * (2 * ν + 3))

/-- Given the two radial moments and L = ν(ν+1), normalize by the dipole
moment 4/5. The algebra starts after evaluating the integrals. -/
theorem moments (ν L : ℝ) (hν : 1 ≤ ν) (hL : L = ν * (ν + 1)) :
    (5/4 : ℝ) * L * (1 + L / ν^2) * (1/(2*ν+1) - 1/(2*ν+3)) =
      transfer ν := by
  subst L
  have h : 0 < ν := by linarith
  unfold transfer
  field_simp
  ring

theorem dipole : transfer 1 = 1 := by norm_num [transfer]

theorem transfer_bounds (ν : ℝ) (hν : 1 ≤ ν) :
    1 ≤ transfer ν ∧ transfer ν ≤ 5/4 := by
  have hd : 0 < 2 * (2 * ν + 3) := by linarith
  unfold transfer
  exact ⟨(le_div_iff₀ hd).mpr (by linarith), (div_le_iff₀ hd).mpr (by linarith)⟩

variable {I : Type*} (s : Finset I) (ν e b : I → ℝ)

noncomputable def normalized : ℝ :=
  ∑ i ∈ s, transfer (ν i) * b i * e i

noncomputable def firstBand : ℝ :=
  ∑ i ∈ s, if ν i = 1 then e i else 0

noncomputable def higherCost : ℝ :=
  ∑ i ∈ s, if ν i = 1 then 0 else e i

/-- At the chosen radius, b represents the supplied powers r^(2ν-2).
Only their bounds and the value on the first band enter the proof. -/
theorem residual (B : ℝ)
    (degrees : ∀ i ∈ s, 1 ≤ ν i) (costs : ∀ i ∈ s, 0 ≤ e i)
    (first : ∀ i ∈ s, ν i = 1 → b i = 1)
    (other : ∀ i ∈ s, ν i ≠ 1 → 0 ≤ b i ∧ b i ≤ B) :
    0 ≤ normalized s ν e b - firstBand s ν e ∧
      normalized s ν e b - firstBand s ν e ≤ 5/4 * B * higherCost s ν e := by
  unfold normalized firstBand higherCost
  rw [← sum_sub_distrib, mul_sum]
  constructor
  · apply sum_nonneg
    intro i hi
    by_cases h : ν i = 1
    · simp [h, first i hi h, dipole]
    · simp only [if_neg h, sub_zero]
      have hp : 0 ≤ transfer (ν i) := le_trans (by norm_num) (transfer_bounds _ (degrees i hi)).1
      exact mul_nonneg (mul_nonneg hp (other i hi h).1) (costs i hi)
  · apply sum_le_sum
    intro i hi
    by_cases h : ν i = 1
    · simp [h, first i hi h, dipole]
    · simp only [if_neg h, sub_zero]
      obtain ⟨h₀, h₁⟩ := other i hi h
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul (transfer_bounds _ (degrees i hi)).2 h₁ h₀ (by norm_num)) (costs i hi)

/-- A lower limit from a measured projection norm. The calibration and
the nonnegative spectral remainder are explicit inputs. -/
theorem coefficient_floor (measured δ norm scale dip coeff : ℝ)
    (hn : 0 ≤ norm) (hs : 0 ≤ scale)
    (error : |measured - norm| ≤ δ)
    (calibration : scale * norm^2 ≤ dip) (remainder : 0 ≤ coeff - dip) :
    scale * (max 0 (measured - δ))^2 ≤ coeff := by
  have h : max 0 (measured - δ) ≤ norm :=
    max_le hn (by linarith [(abs_le.mp error).2])
  have hsq := pow_le_pow_left₀ (le_max_left _ _) h 2
  exact (mul_le_mul_of_nonneg_left hsq hs).trans (calibration.trans (sub_nonneg.mp remainder))

/-- Transfer a lower bound on the identified source to a fixed-volume area
deficit only if both the first law and stationarity hold on that same ball.
The factor k includes any conversion from normalized source units. -/
theorem area_floor (lower source k entropy η area eb es : ℝ)
    (hk : 0 ≤ k) (hη : 0 < η) (identified : lower ≤ source)
    (firstLaw : |entropy - k * source| ≤ eb)
    (stationary : |entropy + η * area| ≤ es) :
    (k * lower - eb - es) / η ≤ -area := by
  apply (div_le_iff₀ hη).mpr
  linarith only [(abs_le.mp firstLaw).1, (abs_le.mp stationary).2,
    mul_le_mul_of_nonneg_left identified hk]

/-- A geometric reading additionally requires the calibrated area expansion.
Here contraction denotes the one supplied directional contraction. -/
theorem contraction_floor (deficit area C contraction ea : ℝ)
    (hC : 0 < C) (bound : deficit ≤ -area)
    (geometry : |area + C * contraction| ≤ ea) :
    (deficit - ea) / C ≤ contraction := by
  apply (div_le_iff₀ hC).mpr
  linarith only [bound, (abs_le.mp geometry).1]

assert_no_sorry moments
assert_no_sorry dipole
assert_no_sorry transfer_bounds
assert_no_sorry residual
assert_no_sorry coefficient_floor
assert_no_sorry area_floor
assert_no_sorry contraction_floor

#print axioms moments
#print axioms dipole
#print axioms transfer_bounds
#print axioms residual
#print axioms coefficient_floor
#print axioms area_floor
#print axioms contraction_floor

end Thread.Diamond
