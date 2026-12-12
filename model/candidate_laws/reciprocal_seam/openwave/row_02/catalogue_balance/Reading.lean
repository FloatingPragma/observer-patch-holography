import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! A local stock test, a limitation of the link meter and a conditional
weighing on a separate total-energy meter. The replay must check the
seven input columns and that the receiving probe starts vacant. -/

namespace ReciprocalSeam.CatalogueBalance

/-- Input order is vacancy, three colours, upper, lower, double. -/
abbrev Stock := Fin 7

def chargeThirds (s : Stock) : ℤ :=
  if s = 0 ∨ s = 4 then 0 else if s = 5 ∨ s = 6 then -3 else 1

/-- Ordinary repair with a vacancy is quiet unless the input is a double. -/
abbrev quiet (s : Stock) : Prop := s ≠ 6

/-- Outward change at the tested end on a full exchange with a vacancy.
The comparison uses the change even when the starting flux is nonzero. -/
def outwardChange (s : Stock) : ℤ := chargeThirds 0 - chargeThirds s

theorem identify_lower : ∀ s : Stock, (quiet s ∧ outwardChange s = 3) ↔ s = 5 := by
  decide

/-- The exchange alone ties a double with a lower. The quiet result alone
ties an upper with a lower. -/
theorem single_tests_ambiguous :
    (outwardChange 6 = outwardChange 5 ∧ (6 : Stock) ≠ 5) ∧
    (quiet 4 ∧ quiet 5 ∧ (4 : Stock) ≠ 5) := by
  decide

noncomputable section

/-- Two initially blank links. Read their final signed fluxes in thirds.
The factor 36 is twice the declared action unit at κ = 18. -/
def routeMeter (x y : ℝ) : ℝ := (x^2 + y^2) / 36

theorem route_readings :
    routeMeter 3 0 = 1/4 ∧
    routeMeter 3 3 = 1/2 ∧
    routeMeter 3 3 = routeMeter 3 0 + routeMeter 0 3 ∧
    routeMeter (3 - 3) (3 - 3) = 0 := by
  norm_num [routeMeter]

/-- One arrival after two crossings and two arrivals after one crossing
each have the same summed reading. -/
theorem no_arrival_decoder (count : ℝ → ℕ) :
    ¬ (count (routeMeter 3 3) = 1 ∧
       count (routeMeter 3 0 + routeMeter 0 3) = 2) := by
  rw [route_readings.2.2.1]
  rintro ⟨one, two⟩
  exact absurd (one.symm.trans two) (by decide)

/-- Hypothesis for an independently calibrated, blank-subtracted total
balance. Each body contributes M and each loaded link contributes W. -/
def Y (M W : ℝ) (n k : ℕ) : ℝ := n * M + k * W

/-- Fix the two-body prediction before consulting the joint reading. -/
theorem predict_pair (M W a : ℝ) (ha : a = Y M W 1 1) :
    Y M W 2 2 = 2*a := by
  norm_num [Y] at ha ⊢
  linarith

theorem recover_balance (M W a b d : ℝ)
    (ha : a = Y M W 1 1) (hb : b = Y M W 1 2) (hd : d = Y M W 2 2) :
    M = 2*a - b ∧ M = d - b ∧ W = b - a ∧ d = 2*a := by
  refine ⟨?_, ?_, ?_, hd.trans (predict_pair M W a ha)⟩
  all_goals norm_num [Y] at ha hb hd
  all_goals linarith

/-- Bound the error in the equal-link subtraction without assuming
statistical independence of the two readings. -/
theorem mass_error_bound (M W b d eb ed : ℝ)
    (hb : |b - Y M W 1 2| ≤ eb) (hd : |d - Y M W 2 2| ≤ ed) :
    |(d - b) - M| ≤ ed + eb := by
  rw [abs_le] at hb hd ⊢
  norm_num [Y] at hb hd
  constructor <;> linarith

end
end ReciprocalSeam.CatalogueBalance
