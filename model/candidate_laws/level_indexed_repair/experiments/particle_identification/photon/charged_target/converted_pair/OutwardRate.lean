import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Positive outlet counts on the B, D and X preparations. -/
namespace OPH.CatchRate

/-- Each symbol is a nonnegative response per deposited unit. Each counted
edge may be assigned a nonnegative immediate reward on completing a turn. -/
theorem adjacent_bounds {b d x n : ℝ} (hub : b+x+n ≤ 3*d)
    (leafB : d ≤ 3*b) (leafX : d ≤ 3*x) (hn : 0 ≤ n) :
    d ≤ 3*b ∧ d ≤ 3*x ∧ 3*x ≤ 8*d ∧ 3*b ≤ 8*d := by
  exact ⟨leafB, leafX, by linarith, by linarith⟩

theorem branch_bound {b d x n : ℝ} (hub : b+x+n ≤ 3*d)
    (leafB : d ≤ 3*b) (leafN : d ≤ 3*n) : 3*x ≤ 7*d := by linarith

/-- D-normalized counts at the three corners before summing over outlets. -/
theorem three_corners (lo hi a c t : ℝ) (asc : lo ≤ hi)
    (ha : 0 ≤ a) (hc : 0 ≤ c) (ht : 0 ≤ t) :
    let d := a+c+t
    let b := lo*a+lo*c+hi*t
    let x := hi*a+lo*c+lo*t
    lo*d ≤ b ∧ lo*d ≤ x ∧ b+x ≤ (lo+hi)*d := by
  dsimp
  have za := mul_nonneg (sub_nonneg.mpr asc) ha
  have zc := mul_nonneg (sub_nonneg.mpr asc) hc
  have zt := mul_nonneg (sub_nonneg.mpr asc) ht
  exact ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- A charge magnitude ratio of three predicts an elastic rate ratio of nine. -/
theorem response_efficiency {d x ed ex scale : ℝ} (pos : 0 < scale)
    (dobs : d=ed*scale) (xobs : x=9*ex*scale) (raw : 3*x ≤ 8*d) :
    27*ex ≤ 8*ed := by
  by_contra! h
  have strict := mul_lt_mul_of_pos_right h pos
  rw [dobs, xobs] at raw
  nlinarith

end OPH.CatchRate
