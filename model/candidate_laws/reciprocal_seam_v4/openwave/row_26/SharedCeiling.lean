import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The shared class and the eight terminal records of exterior_bins.
The reference split is in the convention of EinsteinBranch.Entropy.
The measured ticket slope is the only dynamical input. -/

namespace ReciprocalSeam.SharedCeiling
open Real Finset
noncomputable section

def count : Fin 4 → ℝ := ![4,2,1,1]
def ticket : Fin 4 → ℝ := ![0,1,2,2]
def label : Fin 8 → Fin 4 := ![0,0,0,0,1,1,2,3]
def group (p : Fin 8 → ℝ) : Fin 4 → ℝ :=
  ![p 0+p 1+p 2+p 3,p 4+p 5,p 6,p 7]
def gain := 9 * log 2 / 32
def bulk (i : Fin 4) := -log (count i / 8) / (2 * π)
def edge (i : Fin 4) := log (count i)
def H {n : ℕ} (p : Fin n → ℝ) := -∑ i, p i * log (p i)

theorem gain_pos : 0 < gain :=
  div_pos (mul_pos (by norm_num) (log_pos (by norm_num))) (by norm_num)

private theorem logs (i : Fin 4) :
    log (count i / 8) = -(1 + ticket i) * log 2 ∧
    edge i = (2 - ticket i) * log 2 := by
  have l : log 8 = 3 * log 2 := by
    rw [show (8 : ℝ) = 2^3 by norm_num, log_pow]; norm_num
  have k : log 4 = 2 * log 2 := by
    rw [show (4 : ℝ) = 2^2 by norm_num, log_pow]; norm_num
  rw [log_div (by fin_cases i <;> norm_num [count]) (by norm_num), l]
  fin_cases i <;> norm_num [count,ticket,edge,k] <;> ring

/-- Pointwise premise for Thermodynamics.thermoFirstLawData_passes,
with the blank 1/8, class modular surprise and the actual extension counts. -/
theorem split (j : Fin 8) :
    -log (1/8) = 2*π * bulk (label j) + edge (label j) := by
  have l : log 8 = 3 * log 2 := by
    rw [show (8 : ℝ) = 2^3 by norm_num, log_pow]; norm_num
  unfold bulk
  rw [mul_div_cancel₀ _ (mul_ne_zero (by norm_num) pi_ne_zero),
      (logs _).1, (logs _).2, log_div (by norm_num) (by norm_num), log_one, l]
  ring

/-- Finite counts may include unused words away from the blank. -/
theorem ceiling (p : Fin 8 → ℝ) (hp : ∀ i, 0 ≤ p i) (hn : ∑ i, p i = 1) :
    H p ≤ log 8 := by
  have h : ∀ i, p i * (log (1/8) - log (p i)) ≤ 1/8 - p i := by
    intro i
    rcases (hp i).eq_or_lt with e | e
    · rw [← e, zero_mul, sub_zero]; norm_num
    have step := mul_le_mul_of_nonneg_left
      (log_le_sub_one_of_pos (div_pos (show (0 : ℝ) < 1/8 by norm_num) e)) e.le
    rw [log_div (by norm_num) e.ne', mul_sub (p i) _ 1, mul_div_cancel₀ _ e.ne',
        mul_one] at step
    exact step
  have hs := sum_le_sum (s := univ) fun i _ => h i
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hn, sum_const, card_univ,
    Fintype.card_fin, nsmul_eq_mul, log_div (by norm_num : (1:ℝ) ≠ 0)
    (by norm_num : (8:ℝ) ≠ 0), log_one] at hs
  unfold H
  linarith only [hs]

theorem saturation : H (fun _ : Fin 8 => 1/8) = log 8 := by
  simp only [H, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul,
    log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (8:ℝ) ≠ 0), log_one]
  norm_num
  ring

private theorem derivative {n : ℕ} {p : ℝ → Fin n → ℝ} {v : Fin n → ℝ}
    (d : ∀ i, HasDerivAt (fun t => p t i) (v i) 0)
    (blank : ∀ i, p 0 i ≠ 0) (mass : ∑ i, v i = 0) :
    HasDerivAt (fun t => H (p t)) (-(∑ i, v i * log (p 0 i))) 0 := by
  have h : ∀ i, HasDerivAt (fun t => p t i * log (p t i))
      (v i * log (p 0 i) + v i) 0 := by
    intro i
    convert (d i).mul ((d i).log (blank i)) using 1
    dsimp
    rw [mul_div_cancel₀ _ (blank i)]
  have a := HasDerivAt.fun_sum (u := univ) fun i _ => h i
  rw [sum_add_distrib, mass, add_zero] at a
  exact a.neg

private theorem regroup (v : Fin 8 → ℝ) : ∑ i, group v i = ∑ i, v i := by
  norm_num [group, Fin.sum_univ_succ]
  change (v 0 + v 1 + v 2 + v 3) + (v 4 + v 5 + (v 6 + v 7)) =
    v 0 + (v 1 + (v 2 + (v 3 + (v 4 + (v 5 + (v 6 + v 7))))))
  ring

/-- Differentiate the actual probabilities of *each* joint label. The
normalization and the score constraint are on first variations. -/
theorem balance {p : ℝ → Fin 8 → ℝ} {v : Fin 8 → ℝ} {q : ℝ}
    (d : ∀ i, HasDerivAt (fun t => p t i) (v i) 0)
    (blank : ∀ i, p 0 i = 1/8) (mass : ∑ i, v i = 0)
    (score : 32 * ∑ i, group v i * ticket i = 9*q) :
    HasDerivAt (fun t => H (group (p t))) (gain*q) 0 ∧
    HasDerivAt (fun t => H (p t)) 0 0 ∧
    HasDerivAt (fun t => H (p t) - H (group (p t))) (-(gain*q)) 0 ∧
    (∑ i, group v i * edge i) = -(gain*q) := by
  have jd := derivative d (fun i => by rw [blank]; norm_num) mass
  simp only [blank, ← sum_mul, mass, zero_mul, neg_zero] at jd
  have cg : ∀ i, HasDerivAt (fun t => group (p t) i) (group v i) 0 := by
    intro i
    fin_cases i
    · exact (((d 0).add (d 1)).add (d 2)).add (d 3)
    · exact (d 4).add (d 5)
    · exact d 6
    · exact d 7
  have cb : ∀ i, group (p 0) i = count i / 8 := by
    intro i
    fin_cases i <;> norm_num [group,count,blank]
  have cm : ∑ i, group v i = 0 := (regroup v).trans mass
  have pos : ∀ i, group (p 0) i ≠ 0 := by
    intro i
    rw [cb]
    fin_cases i <;> norm_num [count]
  have cd := derivative (p := fun t => group (p t)) cg pos cm
  have ho : (∑ i, group v i * log (group (p 0) i)) = -(gain*q) := by
    simp only [cb, fun i => (logs i).1, ← mul_assoc, mul_neg, mul_add,
      mul_one, sum_neg_distrib, ← sum_mul, sum_add_distrib, cm]
    unfold gain
    linarith only [congrArg (fun t => t * log 2) score]
  rw [ho, neg_neg] at cd
  refine ⟨cd,jd,by simpa only [zero_sub] using jd.sub cd,?_⟩
  simp only [fun i => (logs i).2, ← mul_assoc, mul_sub, ← sum_mul,
    sum_sub_distrib, cm]
  unfold gain
  linarith only [congrArg (fun t => t * log 2) score]

/-- A calibrated area slope on one admitted fixed-volume comparison u
leaves a gain-independent test on a second comparison. -/
theorem held_test {au qu a q η : ℝ} (nonzero : au ≠ 0)
    (cal : gain*qu + η*au = 0) :
    gain*q + η*a = 0 ↔ au*q = qu*a := by
  constructor
  · intro h
    apply mul_left_cancel₀ gain_pos.ne'
    linarith only [congrArg (fun t => t*au) h, congrArg (fun t => t*a) cal]
  · intro h
    apply mul_left_cancel₀ nonzero
    linarith only [congrArg (fun t => gain*t) h, congrArg (fun t => t*a) cal]

assert_no_sorry gain_pos
assert_no_sorry split
assert_no_sorry ceiling
assert_no_sorry saturation
assert_no_sorry balance
assert_no_sorry held_test

end
end ReciprocalSeam.SharedCeiling
