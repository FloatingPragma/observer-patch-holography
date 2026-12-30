import Mathlib.Tactic

namespace OPH.PacketBankTest

/-- Two entire three-door turns identify the sum of the two outer gains. -/
theorem sum_of_outlets (x y z f l r : ℝ)
    (ring : 3*y = x+f+z) (outer : 3*f = y+l+r) :
    l+r+3*(x+z) = 8*y := by linarith

/-- A residue-zero ring gain is an integer multiple of three. If the
combined probe (including neighbouring reference readings) excludes ±24,
the gain vanishes. Endpoint signs and individual outlet gains may differ. -/
theorem strict_window (x z f l r : ℝ) (k : ℤ)
    (ring : 3*(3*(k:ℝ)) = x+f+z) (outer : 3*f = 3*(k:ℝ)+l+r)
    (window : |l+r+3*(x+z)| < 24) : k = 0 := by
  have eqn := sum_of_outlets x (3*(k:ℝ)) z f l r ring outer
  rw [abs_lt] at window
  have lo : (-1:ℝ) < k := by linarith [window.1]
  have hi : (k:ℝ) < 1 := by linarith [window.2]
  have ilo : (-1:ℤ) < k := by exact_mod_cast lo
  have ihi : k < (1:ℤ) := by exact_mod_cast hi
  omega

/-- With calibrated opposite neighbours a nonzero sheet requires at least
one outer catcher to have absolute gain at least twelve. -/
theorem two_caps (x z f l r : ℝ) (k : ℤ)
    (ring : 3*(3*(k:ℝ)) = x+f+z) (outer : 3*f = 3*(k:ℝ)+l+r)
    (balanced : x+z = 0) (left : |l| < 12) (right : |r| < 12) : k = 0 := by
  apply strict_window x z f l r k ring outer
  rw [balanced]
  rw [abs_lt] at left right ⊢
  constructor <;> linarith [left.1,left.2,right.1,right.2]

end OPH.PacketBankTest
