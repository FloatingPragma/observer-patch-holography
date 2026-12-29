import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! What transporting a signed charge through both outlets would require. -/
namespace OPH.CatchMotion

theorem two_door_residual {d x l r : ℝ} (turn : 3*x=d+l+r) :
    |x-d| ≤ 2 * max |l-x| |r-x| := by
  calc
    |x-d| = |(l-x)+(r-x)| := by congr 1; linarith
    _ ≤ |l-x|+|r-x| := abs_add_le ..
    _ ≤ 2 * max |l-x| |r-x| := by
      linarith [le_max_left |l-x| |r-x|, le_max_right |l-x| |r-x|]

theorem exact_first {d x l r : ℝ} (turn : 3*x=d+l+r) (complete : l=x) :
    r-x=x-d := by linarith

theorem crossed_sources {b l r : ℝ} (turn : l+r=8) :
    4-b ≤ max |l-b| |r-b| := by
  linarith [le_abs_self (l-b), le_abs_self (r-b),
            le_max_left |l-b| |r-b|, le_max_right |l-b| |r-b|]

/-- A signed local account at R must obey the same balance on issue as at X. -/
theorem loop_difference {d x l r : ℝ} (turn : 3*x=d+l+r) :
    (r-x)-(x-l)=x-d := by linarith

theorem near_D (d x l : ℝ) : (x-l)+(x-d)+d=2*x-l := by linarith

end OPH.CatchMotion
