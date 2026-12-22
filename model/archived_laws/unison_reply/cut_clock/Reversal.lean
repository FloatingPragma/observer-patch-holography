import ObserverPatchHolography.EinsteinBranch.TwoFrequencyClock
import Mathlib.Util.AssertNoSorry

/-!
# Work and clock constraints from a six-edge cut

Measurement, orientation, the detector thresholds and applicability
of the calibrated field action are separate from these implications.
-/

namespace UnisonReply.Cut
open OPH.EinsteinBranch.TwoFrequencyClock

/-- The starting momenta are expressed in inward coordinates. A loop
force sums to zero on the cut. The central kinetic normalization is 1/12. -/
theorem cut_work (x : Fin 6 → ℝ) (s : ℝ) (hx : ∑ i, x i = 0) :
    (∑ i, ((x i + s)^2 - (x i)^2) / 12) = s^2 / 2 := by
  have he (i : Fin 6) :
      ((x i + s)^2 - (x i)^2) / 12 = (s/6) * x i + s^2 / 12 := by ring
  simp_rw [he]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, hx]
  simp
  ring

/-- A change of sign alone does not fix an even response of a
probability. The phasor product removes the odd electric phase. -/
theorem phase_product (a b c φ g : ℝ) :
    (-g * a + φ) + (-g * b - φ) - 2 * (-g * c) = -(g * ((a+b)-2*c)) := by
  ring

/-- Deterministic elapsed turns in the two polarities and the neutral
control. Exact agreement would fix the even part without a winding prior.
The numerical experiment uses finite intervals instead. -/
theorem no_even_shift {a b c low high : ℝ} (hl : low ≠ 0)
    (hirr : Irrational (high / low))
    (h₁ : Real.cos (low * ((a+b)-2*c)) = 1)
    (h₂ : Real.cos (high * ((a+b)-2*c)) = 1) :
    (a+b)/2 = c := by
  have h := elapsed_eq_of_phases hl hirr h₁ h₂
  linarith

theorem ratio :
    Irrational (((3 + Real.sqrt 5) / 2) / ((1 + Real.sqrt 5) / 2)) := by
  have hs : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h₁ : 1 + Real.sqrt 5 > 0 := by positivity
  have he : ((3 + Real.sqrt 5) / 2) / ((1 + Real.sqrt 5) / 2)
      = (1 + Real.sqrt 5) / 2 := by
    apply (div_eq_iff (by linarith)).2
    nlinarith
  rw [he]
  have hi : Irrational (Real.sqrt 5) := by norm_num
  rw [irrational_iff_ne_rational] at hi ⊢
  intro a b hb heq
  have hb' : (b : ℝ) ≠ 0 := by exact_mod_cast hb
  rw [div_eq_div_iff (by norm_num) hb'] at heq
  apply hi (2*a-b) b hb
  apply (eq_div_iff hb').2
  push_cast
  linarith

/-- Centre rows in units of 1/256, after subtracting the neutral
reading at the same wait. Each entry has error at most two. A right
null vector of an admissible matrix normalized to absolute sum one
would have all four centre residuals bounded by two. -/
theorem no_flattening (a b c d : ℝ) (hn : |a| + |b| + |c| + |d| = 1)
    (h₁ : |-128*a + 28*b + 125*c - 72*d| ≤ 2)
    (h₂ : |65*a - 114*b - 30*c + 142*d| ≤ 2)
    (h₃ : |352*a + 47*b - 107*c + 39*d| ≤ 2)
    (h₄ : |176*a + 309*b - 96*c - 61*d| ≤ 2) : False := by
  rw [abs_le] at h₁ h₂ h₃ h₄
  have ha : |a| < 1/4 := by rw [abs_lt]; constructor <;> linarith
  have hb : |b| < 1/4 := by rw [abs_lt]; constructor <;> linarith
  have hc : |c| < 1/4 := by rw [abs_lt]; constructor <;> linarith
  have hd : |d| < 1/4 := by rw [abs_lt]; constructor <;> linarith
  linarith

/-- A pre-reset term that changes by one cannot be offset to
precision below half by any independent common reading. -/
theorem reset_floor (a : ℝ) :
    1/2 ≤ max |a - 1/2| |a + 1/2| := by
  have h := le_max_left |a - 1/2| |a + 1/2|
  have g := le_max_right |a - 1/2| |a + 1/2|
  linarith [le_abs_self (a+1/2), neg_le_abs (a-1/2)]

/-- A sign-independent reading of the cost of both resets leaves
no sign dependence in the potential relative to the single. -/
theorem reset_difference (plus minus : ℝ → ℝ) (cost q : ℝ)
    (hp : plus q - plus 0 = cost) (hm : minus q - minus 0 = cost) :
    plus q - minus q = plus 0 - minus 0 := by
  linarith

/-- On a quiet release, two unit gains land on zero and the third
on s. The other edges have no change in kinetic energy. -/
theorem release_increment (s : ℝ) :
    (1 + ((s + 1)^2 - s^2) + 1) / 12 = (3 + 2*s) / 12 := by ring

/-- Even an arbitrary rule for paying the field from matching data
misses at least one of the two releases by a sixth. -/
theorem payment_floor {α : Type*} (pay : α → ℝ) {x y : α} (same : x = y) :
    1/6 ≤ max |pay x - (3 + 2 * 1)/12| |pay y - (3 + 2 * (-1))/12| := by
  subst y
  have h := le_max_left |pay x - (3 + 2 * 1)/12| |pay x - (3 + 2 * (-1))/12|
  have g := le_max_right |pay x - (3 + 2 * 1)/12| |pay x - (3 + 2 * (-1))/12|
  linarith [neg_le_abs (pay x - (3 + 2 * 1)/12), le_abs_self (pay x - (3 + 2 * (-1))/12)]

assert_no_sorry cut_work
assert_no_sorry phase_product
assert_no_sorry no_even_shift
assert_no_sorry ratio
assert_no_sorry no_flattening
assert_no_sorry reset_floor
assert_no_sorry reset_difference
assert_no_sorry release_increment
assert_no_sorry payment_floor

end UnisonReply.Cut
