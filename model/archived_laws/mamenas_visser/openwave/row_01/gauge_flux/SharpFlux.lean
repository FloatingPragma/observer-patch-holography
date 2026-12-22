import Mathlib

namespace OPH.MamenasVisser.SharpFlux

def crossing (u urev : ℂ) : Bool → Bool → ℂ
  | true, false => u
  | false, true => urev
  | _, _ => 1

/-- An arbitrary orbital matrix element, with one incoming and one settled
sector word. `stay` and `move` include the chosen SWAP sign and normalisation. -/
def amplitude (a b c d : Bool) (u urev stay move : ℂ) : ℂ :=
  (if a = c ∧ b = d then stay else 0) +
    (if a = d ∧ b = c then crossing u urev a b * move else 0)

def branchFactor (a b c d : Bool) (u urev : ℂ) : ℂ :=
  if a = d ∧ b = c then crossing u urev a b else 1

/-- Equal-sector paths have unit factor. On different sectors a settled
word separates the crossed term from the uncrossed term. -/
theorem factorization (a b c d : Bool) (u urev stay move : ℂ) :
    amplitude a b c d u urev stay move =
      branchFactor a b c d u urev * amplitude a b c d 1 1 stay move := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [amplitude, branchFactor, crossing]

theorem unit_factor (a b c d : Bool) (u urev : ℂ)
    (hu : ‖u‖ = 1) (hv : ‖urev‖ = 1) :
    ‖branchFactor a b c d u urev‖ = 1 := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [branchFactor, crossing, hu, hv]

/-- The two returning positive histories can be distinguished by their
intermediate sector records. Their original-start probabilities add. -/
theorem sharp_triangle : (1/4 : ℝ)^2 + (1/4 : ℝ)^3 = 5/64 := by norm_num

/-- The same initial stock can instead have coherent return amplitude
1/4+(x+iy)/8. Its probability resolves the real part of the loop character. -/
theorem coherent_triangle (x y : ℝ) (unit : x^2+y^2=1) :
    (1/4+x/8)^2+(y/8)^2 = 5/64+x/16 := by nlinarith

end OPH.MamenasVisser.SharpFlux
