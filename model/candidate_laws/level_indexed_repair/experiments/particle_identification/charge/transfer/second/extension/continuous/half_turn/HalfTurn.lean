import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Conditional comparisons on four unit response vectors, using real and
imaginary coordinates. Ordinary work prices do not establish these vectors. -/
namespace OPH.CatchHalfTurn
variable {ι : Type*} [Fintype ι]

def innerRe (a b : ι → ℝ) : ℝ := ∑ i, a i * b i
noncomputable def bright (a b : ι → ℝ) : ℝ := (1 + innerRe a b) / 2

/-- Three relative bright fractions around a closed triangle. -/
theorem closed (a b c : ι → ℝ)
    (ua : innerRe a a = 1) (ub : innerRe b b = 1) (uc : innerRe c c = 1) :
    3 / 4 ≤ bright a b + bright b c + bright c a := by
  have h : 0 ≤ ∑ i, (a i + b i + c i)^2 :=
    Finset.sum_nonneg fun i _ => sq_nonneg _
  have exp (i : ι) : (a i + b i + c i)^2 =
      a i * a i + b i * b i + c i * c i +
      2 * (a i * b i + b i * c i + c i * a i) := by ring
  simp_rw [exp, Finset.sum_add_distrib, ← Finset.mul_sum,
    Finset.sum_add_distrib] at h
  unfold bright
  unfold innerRe at *
  linarith

/-- A measured lower bound on the blank-to-triple bright fraction gives
a bound on three consecutive comparisons, without phase additivity. -/
theorem almostClosed (a b c d : ι → ℝ)
    (ua : innerRe a a = 1) (ub : innerRe b b = 1)
    (uc : innerRe c c = 1) (ud : innerRe d d = 1)
    (ε : ℝ) (he : 0 ≤ ε) (near : 1 - ε ≤ bright a d) :
    3 / 4 - Real.sqrt ε ≤ bright a b + bright b c + bright c d := by
  have base := closed a b c ua ub uc
  have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ c (fun i => a i - d i)
  have exp (i : ι) : (a i - d i)^2 =
      a i * a i + d i * d i - 2 * (a i * d i) := by ring
  have cc : ∑ i, c i ^ 2 = 1 := by simpa [sq, innerRe] using uc
  rw [cc, one_mul] at cs
  simp_rw [mul_sub, exp, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    ← Finset.mul_sum] at cs
  unfold bright at near base ⊢
  unfold innerRe at ua ud near base ⊢
  have diff : (∑ i, c i * a i) - (∑ i, c i * d i) ≤ 2 * Real.sqrt ε := by
    by_contra! large
    have pos := Real.sqrt_nonneg ε
    nlinarith [Real.sq_sqrt he]
  linarith

end OPH.CatchHalfTurn
