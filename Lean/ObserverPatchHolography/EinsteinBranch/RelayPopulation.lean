import Mathlib.Algebra.BigOperators.Field
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! An ordinary message always passes on a blank head. A partial head passes one
quarter of the time on an ordinary target and one half on a single. At uniform
pool volume V, adding d fresh singles increases its target probability by d / V.
Weights can describe an arbitrary joint law of the returned stocks and resident
loads. The same law must be held across the two additions. -/

namespace OPH.EinsteinBranch.RelayPopulation

open scoped BigOperators

noncomputable def read (blank transmitting coincidence : ℝ) : ℝ :=
  blank + transmitting / 4 + coincidence / 4

theorem ordinary_addition {ι : Type*} [Fintype ι]
    (w blank transmitting singles : ι → ℝ) (d V : ℝ) :
    (∑ i, w i * read (blank i) (transmitting i) (transmitting i * ((singles i + d) / V))) =
      (∑ i, w i * read (blank i) (transmitting i) (transmitting i * (singles i / V))) +
        (∑ i, w i * transmitting i) * (d / (4 * V)) := by
  rw [Finset.sum_mul, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  unfold read
  by_cases h : V = 0
  · simp [h]
  · field_simp
    ring

def partialRate (b₀ b₁ f : ℝ) : ℝ := (1 - f) * b₀ + f * b₁

noncomputable def signal (base b d V : ℝ) : ℝ := base + b * d / (4 * V)

/-- Both the nuisance zero-addition reading and its correlations cancel. -/
theorem two_dose_population (base b₀ b₁ f x y V : ℝ)
    (hv : V ≠ 0) (hd : y - x ≠ 0) (hb : b₁ - b₀ ≠ 0) :
    ((signal base (partialRate b₀ b₁ f) y V - signal base (partialRate b₀ b₁ f) x V)
        * (4 * V) / (y - x) - b₀) / (b₁ - b₀) = f := by
  unfold signal partialRate
  field_simp
  ring

theorem ordinary_mimic_at_two_doses (base other b₀ b₁ f g x y V : ℝ)
    (hv : V ≠ 0) (hd : y - x ≠ 0) (hb : b₁ - b₀ ≠ 0)
    (hx : signal base (partialRate b₀ b₁ f) x V = signal other (partialRate b₀ b₁ g) x V)
    (hy : signal base (partialRate b₀ b₁ f) y V = signal other (partialRate b₀ b₁ g) y V) :
    f = g := by
  rw [← two_dose_population base b₀ b₁ f x y V hv hd hb,
      ← two_dose_population other b₀ b₁ g x y V hv hd hb, hx, hy]

/-- Every held addition is an affine combination of the two measured signals. -/
theorem held_readout (base b x y t V : ℝ) :
    signal base b ((1-t)*x+t*y) V =
      (1-t)*signal base b x V + t*signal base b y V := by
  unfold signal
  ring

/-- The independent meter may use any frozen reference score, in particular
the negative logarithm of the original four positive head frequencies. -/
theorem paired_score {ι : Type*} [Fintype ι] (t u k : ι → ℝ) (f : ℝ) :
    (∑ i, ((1-f)*t i+f*u i-t i)*k i) = f*(∑ i, (u i-t i)*k i) := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- The native four head cells have signed change (1,-1,-1,1)/14. The
last two reference frequencies coincide. The surviving coefficient has
an explicit positive sign independent of counted exterior motion. -/
theorem native_head_gain :
    ((-Real.log (3/28) + Real.log (11/28) + Real.log (7/28) - Real.log (7/28)) / 14
      = Real.log (11/3) / 14) ∧ 0 < Real.log (11/3) / 14 := by
  constructor
  · have h : Real.log ((11:ℝ)/3) = Real.log (11/28) - Real.log (3/28) := by
      convert Real.log_div (x := (11:ℝ)/28) (y := 3/28) (by norm_num) (by norm_num) using 1
      norm_num
    rw [h]
    ring
  · exact div_pos (Real.log_pos (by norm_num)) (by norm_num)

assert_no_sorry ordinary_addition
assert_no_sorry two_dose_population
assert_no_sorry ordinary_mimic_at_two_doses
assert_no_sorry held_readout
assert_no_sorry paired_score
assert_no_sorry native_head_gain
#print axioms ordinary_addition
#print axioms two_dose_population
#print axioms ordinary_mimic_at_two_doses
#print axioms held_readout
#print axioms paired_score
#print axioms native_head_gain
end OPH.EinsteinBranch.RelayPopulation
