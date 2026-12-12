import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local record implications on the symmetric ten-word rim. -/
namespace OPH.ReciprocalSeam.RimRecords
open Real
noncomputable section

def binary (p : ℝ) := negMulLog p + negMulLog (1-p)

theorem parity (p : ℝ → ℝ) (v : ℝ) (hp : HasDerivAt p v 0) (h : p 0 = 2/5) :
    HasDerivAt (fun t => binary (p t)) (log (3/2) * v) 0 := by
  have a := (hasDerivAt_negMulLog (x := p 0) (by rw [h]; norm_num)).comp 0 hp
  have b := (hasDerivAt_negMulLog (x := 1-p 0) (by rw [h]; norm_num)).comp 0
    (hp.const_sub 1)
  have r := a.fun_add b
  rw [h, show (1 : ℝ)-2/5 = 3/5 by norm_num] at r
  rw [show (3 : ℝ)/2 = (3/5)/(2/5) by norm_num, log_div (by norm_num) (by norm_num)]
  convert r using 1
  ring

/-- The five joint letters need only agree at the reference.
The path is arbitrary subject to first-order normalization. -/
theorem shared (q : Fin 5 → ℝ → ℝ) (w : Fin 5 → ℝ)
    (hq : ∀ i, HasDerivAt (q i) (w i) 0) (start : ∀ i, q i 0 = 1/5)
    (total : ∑ i, w i = 0) :
    HasDerivAt (∑ i, negMulLog ∘ q i) 0 0 := by
  have one : ∀ i, HasDerivAt (negMulLog ∘ q i) ((-log (1/5) - 1) * w i) 0 := by
    intro i
    have h := (hasDerivAt_negMulLog (x := q i 0) (by rw [start]; norm_num)).comp 0 (hq i)
    rwa [start] at h
  have h := HasDerivAt.sum (u := Finset.univ) (fun i _ => one i)
  rwa [← Finset.mul_sum, total, mul_zero] at h

theorem outer (joint p : ℝ → ℝ) (v : ℝ) (h : HasDerivAt joint 0 0)
    (hp : HasDerivAt p v 0) (start : p 0 = 2/5) :
    HasDerivAt (fun t => joint t - binary (p t)) (-(log (3/2) * v)) 0 := by
  simpa using h.fun_sub (parity p v hp start)

/-- The two impulses give the two moving labels. The five parity
probabilities sum to the variable part of the material energy plus two. -/
theorem weigh (a b : ℝ) (x y : Fin 5 → ℝ) (quiet : Fin 5 → ℝ)
    (hq : ∑ e, quiet e = 1) (ha : ∑ e, x e = a) (hb : ∑ e, y e = b) :
    (∑ e, (1 - quiet e - x e - y e) / 2) + 50 = 52 - (a+b)/2 := by
  simp only [div_eq_mul_inv]
  rw [← Finset.sum_mul, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
    Finset.sum_sub_distrib, hq, ha, hb]
  simp
  ring

theorem slope (v : Fin 5 → ℝ) (a b : ℝ) (h : ∑ e, v e = -(a+b)/2) :
    (∑ e, log (3/2) * v e) = log (3/2) * (-(a+b)/2) := by
  rw [← Finset.mul_sum, h]

/-- A weak field signal alone cannot separate the two currents. -/
theorem blind (u v t : ℝ) :
    (u - 16*t) + 16*(v+t) = u+16*v ∧
    52 - ((u - 16*t) + (v+t))/2 = 52 - (u+v)/2 + 15*t/2 := by
  constructor <;> ring

theorem recover (a b c d x y z w : ℝ) (h : a*d - b*c ≠ 0)
    (h₁ : a*x+b*y = z) (h₂ : c*x+d*y = w) :
    x = (d*z-b*w)/(a*d-b*c) ∧ y = (a*w-c*z)/(a*d-b*c) := by
  rw [← h₁, ← h₂]
  constructor <;> apply (eq_div_iff h).mpr <;> ring

assert_no_sorry parity
assert_no_sorry shared
assert_no_sorry outer
assert_no_sorry weigh
assert_no_sorry slope
assert_no_sorry blind
assert_no_sorry recover
end
end OPH.ReciprocalSeam.RimRecords
