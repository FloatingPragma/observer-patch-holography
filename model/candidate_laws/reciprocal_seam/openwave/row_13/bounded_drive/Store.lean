import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false
namespace ReciprocalSeam.BoundedDrive

/-- A fixed total label admits the entire retained field block. -/
theorem margin (b x y m w : ℤ) (low : m ≤ b) (high : b ≤ m + w)
    (x0 : 0 ≤ x) (x1 : x ≤ m) (y0 : 0 ≤ y) (y1 : y ≤ m) :
    0 ≤ b+x-y ∧ b+x-y ≤ 2*m+w ∧ y+(b+x-y)=x+b := by
  constructor
  · omega
  · constructor <;> omega

/-- A second operation on the same store leaves no intermediate label. -/
theorem reuse (b x y z : ℤ) : b+x-y+y-z = b+x-z := by omega

/-- The polar factor error on a singular direction is controlled by leakage. -/
theorem polar_error (s : ℝ) (lo : 0 ≤ s) (hi : s ≤ 1) :
    (1-s)^2 ≤ 1-s^2 := by
  nlinarith [mul_nonneg lo (sub_nonneg.mpr hi)]

/-- Compare two unnormalised alternatives including rejected copies. -/
theorem retained (a b overlap sq eps distance : ℝ)
    (left : 1-eps ≤ a) (right : 1-eps ≤ b)
    (polarisation : sq = a+b-2*overlap)
    (loss : sq ≤ distance^2) :
    1-eps-distance^2/2 ≤ overlap := by
  linarith

/-- A store cannot remain below the measured mean draw on the same trial set. -/
theorem min_supply (h₀ h b₀ b : ℝ)
    (balance : h₀ + b₀ = h + b) (lower : 0 ≤ b) :
    h - h₀ ≤ b₀ := by linarith

assert_no_sorry margin
assert_no_sorry reuse
assert_no_sorry polar_error
assert_no_sorry retained
assert_no_sorry min_supply
end ReciprocalSeam.BoundedDrive
