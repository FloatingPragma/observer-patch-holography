import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Entropy of incident odd signs on independent copies. The blank rates and
the identification of energy minus pressure with the incident rates are
physical inputs. The joint entropy of signs read on one copy need not add.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SignEntropy.lean -/

namespace ReciprocalSeam.SignEntropy
open Real

noncomputable def binary (p : ℝ) : ℝ := -(p * log p + (1-p) * log (1-p))

private theorem odds : log (7/3) = log (1-3/10) - log (3/10) := by
  rw [show (7:ℝ)/3 = (1-3/10)/(3/10) by norm_num, log_div (by norm_num) (by norm_num)]

theorem slope : HasDerivAt binary (log (7/3)) (3/10 : ℝ) := by
  have p := hasDerivAt_id' (3/10 : ℝ)
  have s := p.const_sub 1
  unfold binary
  convert ((p.mul (p.log (by norm_num))).add (s.mul (s.log (by norm_num)))).neg using 1
  dsimp
  rw [odds]
  ring

/-- A general differentiable path, allowing pressure to change. -/
theorem incident {pL pR : ℝ → ℝ} {t l r q h : ℝ}
    (left : HasDerivAt pL l t) (right : HasDerivAt pR r t)
    (blankL : pL t = 3/10) (blankR : pR t = 3/10)
    (balance : q - h = l+r) :
    HasDerivAt (fun x => binary (pL x) + binary (pR x)) (log (7/3) * (q-h)) t := by
  have a := slope
  have b := slope
  rw [← blankL] at a
  rw [← blankR] at b
  rw [balance, mul_add]
  exact (a.comp t left).add (b.comp t right)

theorem fixed_pressure {pL pR : ℝ → ℝ} {t l r q : ℝ}
    (left : HasDerivAt pL l t) (right : HasDerivAt pR r t)
    (blankL : pL t = 3/10) (blankR : pR t = 3/10)
    (balance : q = l+r) :
    HasDerivAt (fun x => binary (pL x) + binary (pR x)) (log (7/3) * q) t := by
  simpa only [sub_zero] using
    incident (q := q) (h := 0) left right blankL blankR (by rwa [sub_zero])

private theorem part {x a : ℝ} (hx : 0 ≤ x) (ha : 0 < a) :
    x * (log a - log x) ≤ a - x := by
  rcases hx.eq_or_lt with hz | hp
  · rw [← hz, zero_mul, sub_zero]
    exact ha.le
  have h := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos ha hp)) hp.le
  rw [mul_sub, mul_one, mul_div_cancel₀ _ hp.ne', log_div ha.ne' hp.ne'] at h
  exact h

/-- The blank tangent is an upper bound for a finite change, endpoints included. -/
theorem ceiling {p : ℝ} (hp : 0 ≤ p) (hu : p ≤ 1) :
    binary p - binary (3/10) ≤ log (7/3) * (p-3/10) := by
  rw [odds]
  unfold binary
  linarith only [part (a := 3/10) hp (by norm_num),
    part (a := 1-3/10) (sub_nonneg.mpr hu) (by norm_num)]

assert_no_sorry slope
assert_no_sorry incident
assert_no_sorry fixed_pressure
assert_no_sorry ceiling

end ReciprocalSeam.SignEntropy
