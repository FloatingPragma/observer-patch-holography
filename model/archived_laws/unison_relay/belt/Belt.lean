import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Conditional cost and clock bounds on the six-edge belt

The six entries in order are edges 15, 17, 21, 22, 25 and 29. Their
polarities are the lower endpoint's inside indicator less the upper's.
The clock comparison uses measured receiver bins and two calibrated
response opportunities. A static geometry, specific clock assignments
and a relation of measured cost to mass are additional hypotheses.
-/

namespace UnisonRelay.Belt
open Set
noncomputable section

def flux (a b c d e f : ℝ) : ℝ := a + b - c - d - e - f

def K (a b c d e f q : ℝ) : ℝ :=
  ((a+q)^2 + (b+q)^2 + (c-q)^2 + (d-q)^2 + (e-q)^2 + (f-q)^2) / 12

/-- Arbitrary other components can stay in the common background. -/
theorem difference (a b c d e f q : ℝ) :
    K a b c d e f q - K a b c d e f 0 = q^2/2 + q * flux a b c d e f / 6 := by
  unfold K flux
  ring

/-- Equal meter errors cancel from this symmetric comparison. -/
theorem even_contrast (a b c d e f : ℝ) :
    (K a b c d e f 1 + K a b c d e f (-1))/2 - K a b c d e f 0 = 1/2 := by
  unfold K
  ring

theorem charged_cost {a b c d e f q : ℝ} (unit : q^2 = 1)
    (orthogonal : flux a b c d e f = 0) :
    K a b c d e f q - K a b c d e f 0 = 1/2 := by
  rw [difference, unit, orthogonal]
  ring

/-- Other stress, support, timing and apparatus terms must be bounded
independently to constrain the coefficient of the measured field cost. -/
theorem response_bound {gain δ Kdiff r τ ε : ℝ}
    (contrast : Kdiff = 1/2) (model : δ = gain * Kdiff + r)
    (reading : |δ| ≤ τ) (budget : |r| ≤ ε) :
    |gain| ≤ 2 * (τ + ε) := by
  rw [contrast] at model
  obtain ⟨h₁,h₂⟩ := abs_le.mp reading
  obtain ⟨h₃,h₄⟩ := abs_le.mp budget
  apply abs_le.mpr
  constructor <;> linarith

/-- Two delays in half-open sample bins. t and u are true arrival
times in the wall clock's units. Only their difference is needed. -/
theorem clock_bins {t u i n Z r ε : ℝ}
    (a : i - 1 < t) (b : t ≤ i)
    (c : i + n - 1 < u) (d : u ≤ i + n)
    (travel : u - t = n * Z + r) (budget : |r| ≤ ε) :
    |n * Z - n| < 1 + ε := by
  obtain ⟨lo,hi⟩ := abs_le.mp budget
  apply abs_lt.mpr
  constructor <;> linarith

/-- x is areal radius in wall radii, N the lapse, M local compactness
and P the normalized radial pressure. The lapse equation is an input.
The mass assumption is M(x) ≥ C x², and no equation of state is needed. -/
theorem lapse_comparison {C : ℝ} {N : ℝ → ℝ}
    (cont : ContinuousOn N (Icc 0 1))
    (interior_equation : ∀ x ∈ Ioo (0:ℝ) 1, ∃ v M P : ℝ,
      HasDerivAt N v x ∧ C*x^2 ≤ M ∧ M < 1 ∧ 0 ≤ P ∧
      2*x*(1-M)*v = N x*(M+P)) :
    (N 0)^4 ≤ (N 1)^4 * (1-C) := by
  let W : ℝ → ℝ := fun x => (N x)^4 * (1-C*x^2)
  have step : ∀ x ∈ interior (Icc (0:ℝ) 1), ∃ d : ℝ, HasDerivAt W d x ∧ 0 ≤ d := by
    rw [interior_Icc]
    intro x hx
    obtain ⟨v,M,P,hv,hM,hm,hp,h⟩ := interior_equation x hx
    have pos : 0 < x*(1-M) := mul_pos hx.1 (by linarith)
    have pos' : 0 ≤ 1-C*x^2 := by linarith
    have hd := (hv.pow 4).mul
      ((((hasDerivAt_id' x).pow 2).const_mul C).const_sub (1:ℝ))
    refine ⟨_, hd, ?_⟩
    apply nonneg_of_mul_nonneg_right _ pos
    have g := mul_nonneg (sq_nonneg ((N x)^2))
      (add_nonneg (sub_nonneg.mpr hM) (mul_nonneg hp pos'))
    have eq := congrArg (fun a : ℝ => a * (N x)^3 * (1-C*x^2)) h
    dsimp only at eq
    norm_num
    linarith only [g,eq]
  have mono : MonotoneOn W (Icc 0 1) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc (0:ℝ) 1)
    · exact (cont.pow 4).mul (continuousOn_const.sub
        (continuousOn_const.mul (continuousOn_id.pow 2)))
    · intro x hx
      exact (step x hx).choose_spec.1.differentiableAt.differentiableWithinAt
    · intro x hx
      rw [(step x hx).choose_spec.1.deriv]
      exact (step x hx).choose_spec.2
  simpa [W] using mono (left_mem_Icc.mpr zero_le_one) (right_mem_Icc.mpr zero_le_one)
    zero_le_one

/-- Wall time per central proper period bounds compactness when
the ratio of proper periods is one. -/
theorem clock_compactness {C N₀ N₁ Z n δ : ℝ}
    (lapse : N₀^4 ≤ N₁^4 * (1-C)) (positive : 0 < N₀)
    (rate : N₁ = Z*N₀) (hz : 0 < Z) (hn : 0 < n)
    (clock : n * Z - n < δ) :
    n^4 < (n+δ)^4 * (1-C) := by
  rw [rate,mul_pow] at lapse
  have p : 0 < N₀^4 := by positivity
  have q : 1 ≤ Z^4 * (1-C) := by
    apply le_of_mul_le_mul_right _ p
    linarith
  have h : 0 < 1-C := by
    by_contra! bad
    linarith [mul_nonpos_of_nonneg_of_nonpos (by positivity : 0 ≤ Z^4) bad]
  have less : (n*Z)^4 < (n+δ)^4 :=
    pow_lt_pow_left₀ (by linarith) (by positivity) (by decide)
  have high := mul_lt_mul_of_pos_right less h
  rw [mul_pow] at high
  linarith [mul_le_mul_of_nonneg_left q (by positivity : 0 ≤ n^4)]

/-- For a uniform-density static sphere with zero radial pressure at
the wall, y is the positive square root of 1 minus the compactness.
The centre lapse formula for this fluid is a hypothesis. -/
theorem uniform_compactness {C y Z n δ : ℝ}
    (mass : y^2 = 1-C) (regular : 1 < 3*y) (rate : Z*(3*y-1) = 2*y)
    (hn : 0 < n) (hδ : 0 ≤ δ) (clock : n * Z - n < δ) :
    (n+δ)^2 < (n+3*δ)^2 * (1-C) := by
  have bound := mul_lt_mul_of_pos_right (show n*Z < n+δ by linarith)
    (show 0 < 3*y-1 by linarith)
  have lower : n+δ < (n+3*δ)*y := by
    linarith [congrArg (fun a => n*a) rate]
  have upper := pow_lt_pow_left₀ lower (by linarith) (by decide : 2 ≠ 0)
  rw [mul_pow,mass] at upper
  exact upper

/-- Two conditional bounds for the gates at 5 and 33 with a constant
return time. The uniform fluid has the tighter bound. -/
theorem gates_5_33 {C Z : ℝ} (hz : 0 < Z)
    (bins : |28 * Z - 28| < 1) :
    (∀ a b : ℝ, 0 < a → b = Z*a → a^4 ≤ b^4 * (1-C) → C < 92625/707281) ∧
    (∀ y : ℝ, y^2 = 1-C → 1 < 3*y → Z*(3*y-1) = 2*y → C < 120/961) := by
  have bound := (abs_lt.mp bins).2
  constructor
  · intro a b ha rate lapse
    have high := clock_compactness lapse ha rate hz (by norm_num) bound
    linarith
  · intro y hy reg rate
    have high := uniform_compactness hy reg rate (by norm_num) (by norm_num) bound
    linarith

/-- The mass comparison above does not hold for a hollow belt. Suppose
instead all mass lies on a static thin shell at b wall radii. Use the
constant interior lapse matched to a Schwarzschild exterior. -/
theorem shell_compactness {C b Z : ℝ} (outside : C < b)
    (ratio : Z^2 * (b-C) = b*(1-C)) (hz : 0 < Z)
    (bins : |28 * Z - 28| < 1) :
    C*(841-784*b) < 57*b := by
  have bound : 28*Z < 29 := by linarith [(abs_lt.mp bins).2]
  have square := pow_lt_pow_left₀ bound (by positivity) (by decide : 2 ≠ 0)
  have h := mul_lt_mul_of_pos_right square (sub_pos.mpr outside)
  linarith

assert_no_sorry difference
assert_no_sorry even_contrast
assert_no_sorry charged_cost
assert_no_sorry response_bound
assert_no_sorry clock_bins
assert_no_sorry lapse_comparison
assert_no_sorry clock_compactness
assert_no_sorry uniform_compactness
assert_no_sorry gates_5_33
assert_no_sorry shell_compactness

end
end UnisonRelay.Belt
