import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Independent terminal cohorts on the five-holder guide.
The expansion premises for the contacts and the paths are hypotheses.
The scalar comparisons in this file use no fitted distance or mass. -/

namespace Proofs.Contact

variable {I J K P : Type} [Fintype I] [DecidableEq I] [Fintype J]

/-- A right inverse of the screen calibration transfers an entire second
measurement panel to any input in the calibrated linear span. -/
theorem predict (screen : Matrix I J ℝ) (inverse : Matrix J I ℝ)
    (other : Matrix I K ℝ) (mix : Matrix P I ℝ)
    (h : screen * inverse = 1) :
    mix * screen * (inverse * other) = mix * other := by
  rw [Matrix.mul_assoc, ← Matrix.mul_assoc screen, h, Matrix.one_mul]

/-- P starts at near, R at spare. These are linear response contrasts.
The spare is parked when far is inferred as 2R minus the vacuum. -/
theorem primary_contrast (n f v p r : ℝ)
    (hp : p = n/2 + f/4 + v/4) (hr : r = f/2 + v/2) :
    2*p-r = n ∧ 2*r-v = f := by constructor <;> linarith

/-- The first speed is a transition probability. The second observation is
the probability of remaining at near after three contacts on the same arm.
The sign of the imaginary part requires an orientation convention. -/
theorem one_excitation (p x y : ℝ)
    (hp : p = 1/2)
    (norm : x^2 + y^2 = 1-p)
    (hold : (1-p)^2 + (1-p)*p^2 - 2*(1-p)*p*x = 1/8) :
    x = 1/2 ∧ (y = 1/2 ∨ y = -(1/2)) := by
  subst p
  have hx : x = 1/2 := by linarith
  have hy : (y-1/2)*(y+1/2) = 0 := by rw [hx] at norm; nlinarith
  refine ⟨hx, ?_⟩
  rcases mul_eq_zero.mp hy with h|h
  · exact Or.inl (by linarith)
  · exact Or.inr (by linarith)

/-- The FF and NF central probabilities after two returns determine both
real coordinates of the 11 phase in the calibrated single convention. -/
theorem identify (ff nf x y : ℝ)
    (hff : 32*ff = 19 - 2*x + 6*y) (hnf : 32*nf = 11 + 2*x + 2*y) :
    x = 12*nf - 4*ff - 7/4 ∧ y = 4*(ff+nf) - 15/4 := by
  constructor <;> linarith

theorem quarter_turn (x y : ℝ)
    (hff : 32*(17/32 : ℝ) = 19 - 2*x + 6*y)
    (hnf : 32*(13/32 : ℝ) = 11 + 2*x + 2*y) :
    x = 1 ∧ y = 0 := by constructor <;> linarith

/-- A passive occupation counter cannot have a hit probability above the
expected number of arrivals. This implication also allows detector errors. -/
theorem excess (a b both x y z ε : ℝ)
    (hx : x ≤ a + ε) (hy : y ≤ b + ε) (hz : both ≤ z + ε)
    (visible : a + b + 3*ε < both) :
    x + y < z := by linarith

/-- Certificate for a calibrated inverse with readout errors. k bounds
the sum of absolute comparison weights, δ bounds inverse loss. -/
theorem error_coefficient (k c η δ : ℝ)
    (h : k ≤ c + η + (δ + η)*k) (stable : δ + η < 1) :
    k ≤ (c+η)/(1-(δ+η)) := by
  apply (le_div_iff₀ (by linarith : 0 < 1 - (δ+η))).mpr
  linarith

assert_no_sorry predict
assert_no_sorry primary_contrast
assert_no_sorry one_excitation
assert_no_sorry identify
assert_no_sorry quarter_turn
assert_no_sorry excess
assert_no_sorry error_coefficient

end Proofs.Contact
