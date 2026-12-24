import Std

/-! A conditional statement about reported delays. The inputs are the
    differences of the two decisions in each band on L2-407093.
    No clock conversion is part of the implication. -/
namespace Spindle.Latency

/-- An absolute bound on the change of the detector contribution
    between two launches, in the chosen report units. -/
def Within (obs flight bound : Rat) : Prop :=
  -bound ≤ obs - flight ∧ obs - flight ≤ bound

/-- Necessity for any two readers with the same propagation changes.
    The two near differences are 1 and 5, the two far ones 2 and -3. -/
theorem restriction (near far e : Rat)
    (an : Within 1 near e) (af : Within 2 far e)
    (bn : Within 5 near e) (bf : Within (-3) far e) :
    5 ≤ 2 * e ∧ 1 - 2 * e ≤ far - near ∧ far - near ≤ -8 + 2 * e := by
  unfold Within at *
  grind

/-- A constant gap and an increase by one require still more variation. -/
theorem budgets (near far e : Rat)
    (an : Within 1 near e) (af : Within 2 far e)
    (bn : Within 5 near e) (bf : Within (-3) far e) :
    (far = near → 4 ≤ e) ∧ (far - near = 1 → 9 ≤ 2 * e) := by
  have limits := restriction near far e an af bn bf
  grind

/-- Both readers admit nonnegative waits for given propagation delays.
    The near and far decisions follow each send by the listed counts. -/
def Fits (n₁ n₂ f₁ f₂ e : Rat) : Prop :=
  0 ≤ n₁ ∧ n₁ ≤ f₁ ∧ 0 ≤ n₂ ∧ n₂ ≤ f₂ ∧
  n₁ ≤ 16 ∧ n₂ ≤ 17 ∧ f₁ ≤ 34 ∧ f₂ ≤ 36 ∧
  n₁ ≤ 21 ∧ n₂ ≤ 26 ∧ f₁ ≤ 42 ∧ f₂ ≤ 39 ∧
  Within (17 - 16) (n₂ - n₁) e ∧ Within (36 - 34) (f₂ - f₁) e ∧
  Within (26 - 21) (n₂ - n₁) e ∧ Within (39 - 42) (f₂ - f₁) e

/-- The lower bound, a constant separation, and an increase by one
    are attainable with the stated allowances. -/
theorem examples :
    Fits 10 13 22 (43/2) (5/2) ∧ Fits 10 11 22 23 4 ∧
    Fits 10 (21/2) 22 (47/2) (9/2) := by
  unfold Fits Within
  decide +kernel

end Spindle.Latency
