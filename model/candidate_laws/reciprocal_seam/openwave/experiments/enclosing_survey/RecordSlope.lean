import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
Compare the first variations of entropy seen by two receivers on one
105-word preparation. The added record resolves loads and charges but
does not identify the three colours of a positive single.
-/
namespace RecordSlope
open Real Finset

/-- A finite Shannon derivative. Each probability must be nonzero at
the reference, with a normalized first variation. -/
theorem finite_slope {I : Type*} [Fintype I] (p : I → ℝ → ℝ)
    (z : I → ℝ) (h : ∀ i, HasDerivAt (p i) (z i) 0)
    (positive : ∀ i, 0 < p i 0) (mass : ∑ i, z i = 0) :
    HasDerivAt (fun t => -∑ i, p i t * log (p i t))
      (-(∑ i, z i * log (p i 0))) 0 := by
  have cell (i : I) : HasDerivAt (fun t => p i t * log (p i t))
      (z i * log (p i 0) + z i) 0 := by
    have hp := (positive i).ne'
    convert (h i).mul ((h i).log hp) using 1
    field_simp
  have total := HasDerivAt.fun_sum (u := (univ : Finset I)) fun i _ => cell i
  rw [sum_add_distrib, mass, add_zero] at total
  exact total.neg

/-- The initial charge +1 has exactly three unresolved colours. No
other multiplicity survives once the two loads have arrived. -/
theorem charge_reader {I : Type*} [Fintype I] (z p : I → ℝ) (n : I → ℕ)
    (x : ℝ) (mass : ∑ i, z i = 0)
    (ref : ∀ i, p i = 3^(n i) / 105)
    (colour : ∑ i, z i * n i = (3/7)*x + (6/7)*(-x)) :
    -(∑ i, z i * log (p i)) = x * (3/7 * log 3) := by
  have term (i : I) :
      z i * log (p i) = (z i * n i) * log 3 - z i * log 105 := by
    rw [ref i, log_div (by positivity) (by norm_num), log_pow]
    ring
  simp only [term, sum_sub_distrib, ← sum_mul, colour, mass]
  ring

/-- The richer reader retains strictly less than a quarter of the
mask entropy slope for the same unit area change. -/
theorem quarter : 4 * (3/7 * log 3) < log 7 := by
  have h := log_lt_log (show 0 < (3:ℝ)^12 by norm_num)
    (show (3:ℝ)^12 < 7^7 by norm_num)
  rw [log_pow, log_pow] at h
  norm_num at h
  linarith

/-- No choice of a shared area price per hexagon makes both records
stationary with smaller errors, even if that price is free. -/
theorem common_price (a e f : ℝ)
    (mask : |log 7 - a| ≤ e)
    (loads : |3/7 * log 3 - a| ≤ f) :
    3/4 * log 7 < e + f := by
  rw [abs_le] at mask loads
  linarith [quarter]

/-- Resolving all exterior letters removes the first variation. -/
theorem all_letters {I : Type*} [Fintype I] (z : I → ℝ)
    (mass : ∑ i, z i = 0) :
    -(∑ i, z i * log (1/105)) = 0 := by
  rw [← sum_mul, mass, zero_mul, neg_zero]

/-- No other perturbation of two neutral letters per stock preserves
accepted normalization, the single count and regional mean work, up
to scale. The energy row is multiplied by eight. -/
theorem neutral_control (a b c d : ℝ) :
    (3*a + 3*b + 2*c + 2*d = 0 ∧ 3*b + 2*c + 4*d = 0 ∧
      1065*a + 525*b + 372*c + 34*d = 0) ↔
    ∃ t : ℝ, a = 2*t ∧ b = 0 ∧ c = -6*t ∧ d = 3*t := by
  constructor
  · rintro ⟨h1, h2, h3⟩
    exact ⟨a/2, by ring, by linarith, by linarith, by linarith⟩
  · rintro ⟨t,rfl,rfl,rfl,rfl⟩
    exact ⟨by ring, by ring, by ring⟩

/-- On the compensated shift, the changed cells are neutral. Their
reference observer probabilities with both loads have multiplicities
one, five and twenty-five. The marked area slope remains nonzero. -/
theorem compensated (t : ℝ) :
    -(6*t*log (1/105) - 12*t*log (5/105) + 6*t*log (25/105)) = 0 ∧
    2*t + 2 * (-2*t) = -2*t := by
  have h : log (25/105) = 2*log (5/105) - log (1/105) := by
    rw [show (25:ℝ)/105 = (5/105)*(5/105)/(1/105) by norm_num,
      log_div (by norm_num) (by norm_num), log_mul (by norm_num) (by norm_num)]
    ring
  rw [h]
  constructor <;> ring

assert_no_sorry neutral_control
assert_no_sorry compensated
assert_no_sorry finite_slope
assert_no_sorry charge_reader
assert_no_sorry quarter
assert_no_sorry common_price
assert_no_sorry all_letters
end RecordSlope
