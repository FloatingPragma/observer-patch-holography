import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
# Native primary reference on a finite dependency cut

The two Books transcribe the sharp primary antecedents of the named
births. The proof concerns a fixed admitted Book and the ordinary
independently initialized sharp input model. It does not identify the
finite boundary register with a decoded proper area or a stress.
-/
namespace OPH.EinsteinBranch.PrimaryReferenceSelection

abbrev Load := Fin 3

def sharp (b : Bool) : Load := if b then 2 else 0
def opposite (a b : Load) : Bool :=
  (a == 0 && b == 2) || (a == 2 && b == 0)
def after (a b : Load) : Load := if opposite a b then 1 else a
def loadWeight (a : Load) : ℕ := if a = 1 then 5 else 1

/-- The first birth in the original aperture has no primary antecedent.
Before the second, the left guard can itself settle, and the right
target endpoint undergoes two earlier contacts. -/
def original (b : Bool) (g0 g1 g2 g3 : Load) : Bool :=
  opposite (after (sharp b) (after g1 g0)) (after (after (sharp (!b)) g2) g3)

/-- On the held aperture the competing gate preempts one side of the
first birth. If the birth survives, the joining contact to the second
birth sees a single, and so cannot preempt the second. -/
def held (a b : Bool) (guard : Load) : Bool :=
  let right := after (sharp (!a)) guard
  let first := opposite (sharp a) right
  let rightAfter := after right (sharp a)
  let leftOfSecond := after (sharp b) rightAfter
  first && opposite leftOfSecond (sharp (!b))

theorem original_competing_word (b : Bool) :
    (∑ g0 : Load, ∑ g1 : Load,
      if opposite (sharp b) (after g1 g0) then loadWeight g0 * loadWeight g1 else 0) = 6 := by
  cases b <;> decide

theorem held_survives_iff_guard_is_not_opposite (a b : Bool) (g : Load) :
    held a b g = !(opposite (sharp (!a)) g) := by
  cases a <;> cases b <;> fin_cases g <;> decide

set_option maxRecDepth 4096 in
theorem original_accepted_weight (b : Bool) :
    (∑ g0 : Load, ∑ g1 : Load, ∑ g2 : Load, ∑ g3 : Load,
      if original b g0 g1 g2 g3 then
        loadWeight g0 * loadWeight g1 * loadWeight g2 * loadWeight g3 else 0) = 1548 := by
  cases b <;> decide

theorem held_accepted_weight (a b : Bool) :
    (∑ g : Load, if held a b g then loadWeight g else 0) = 6 := by
  cases a <;> cases b <;> decide

/-- Keeping a guard fixed to double admits only one sign at the first
birth. Swapping that guard to vacuum flips the favored sign. -/
theorem held_fixed_guard_changes_support (a b : Bool) :
    held a b 2 = !a ∧ held a b 0 = a := by
  cases a <;> cases b <;> decide

theorem independent_selected_orientation (w : ℚ) (h : 0 < w) :
    w / (w + w + w + w) = 1 / 4 := by
  have hn : w + w + w + w ≠ 0 := by positivity
  apply (div_eq_iff hn).mpr
  ring

/-- The guard contributes one saved input slot at each extreme and
five at a single. Sum over the second birth while retaining the first
collar and guard reports. -/
def retainedGuardWeight (a : Bool) (g : Load) : ℕ :=
  (if held a false g then loadWeight g else 0) +
    (if held a true g then loadWeight g else 0)

theorem retained_guard_counts :
    [retainedGuardWeight false 0, retainedGuardWeight false 1, retainedGuardWeight false 2,
     retainedGuardWeight true 0, retainedGuardWeight true 1, retainedGuardWeight true 2] =
    [0,10,2,2,10,0] := by decide

/-- Both signed means are zero. The joint moment is nonzero even
though the product of the matched separate means is zero. -/
theorem held_guard_covariance :
    ((retainedGuardWeight false 2 : ℚ) * (-2) +
      (retainedGuardWeight true 0 : ℚ) * (-2)) / 24 = -1 / 3 := by
  rw [show retainedGuardWeight false 2 = 2 by decide,
    show retainedGuardWeight true 0 = 2 by decide]
  norm_num

/-- With both native weak placements read independently of the guard
given the primary orientation, the sign-to-flux gain is 3/4. The
centered square does not supply this contrast. -/
theorem held_guard_electric_covariance :
    ((retainedGuardWeight false 2 : ℚ) * (-3 / 2) +
      (retainedGuardWeight true 0 : ℚ) * (-3 / 2)) / 24 = -1 / 4 := by
  rw [show retainedGuardWeight false 2 = 2 by decide,
    show retainedGuardWeight true 0 = 2 by decide]
  norm_num

/-- Count the two signed collars and two coins actually visible across the cut.
Signs are in units of two. Each exterior record is enumerated once. -/
def exteriorWords (target : Int) : Nat :=
  ∑ a : Bool, ∑ b : Bool, ∑ _c : Bool, ∑ _d : Bool,
    if (if a then (2 : Int) else -2) + (if b then (2 : Int) else -2) = target then 1 else 0

theorem signed_sum_completion_counts :
    (exteriorWords (-4), exteriorWords 0, exteriorWords 4) = (4, 8, 4) := by decide

/-- At matched proper volume the common offset cancels. The measured
zero and extreme sums carry respectively three and two completion bits.
This implication permits independently bounded calibration errors. -/
theorem signed_sum_area_contrast (eta aZero aExtreme offset eZero eExtreme : ℝ)
    (zeroFit : |3 - eta * aZero - offset| ≤ eZero)
    (extremeFit : |2 - eta * aExtreme - offset| ≤ eExtreme) :
    |eta * (aZero - aExtreme) - 1| ≤ eZero + eExtreme := by
  rw [abs_le] at zeroFit extremeFit ⊢
  constructor <;> nlinarith [zeroFit.1, zeroFit.2, extremeFit.1, extremeFit.2]

theorem signed_sum_requires_larger_area (eta aZero aExtreme offset eZero eExtreme : ℝ)
    (gain : 0 < eta) (budget : eZero + eExtreme < 1)
    (zeroFit : |3 - eta * aZero - offset| ≤ eZero)
    (extremeFit : |2 - eta * aExtreme - offset| ≤ eExtreme) : aExtreme < aZero := by
  have h := (abs_le.mp (signed_sum_area_contrast eta aZero aExtreme offset
    eZero eExtreme zeroFit extremeFit)).1
  have positive : 0 < eta * (aZero - aExtreme) := by linarith
  exact sub_pos.mp ((mul_pos_iff_of_pos_left gain).mp positive)

assert_no_sorry signed_sum_completion_counts
assert_no_sorry signed_sum_area_contrast
assert_no_sorry signed_sum_requires_larger_area

assert_no_sorry original_competing_word
assert_no_sorry held_survives_iff_guard_is_not_opposite
assert_no_sorry original_accepted_weight
assert_no_sorry held_accepted_weight
assert_no_sorry held_fixed_guard_changes_support
assert_no_sorry independent_selected_orientation
assert_no_sorry retained_guard_counts
assert_no_sorry held_guard_covariance
assert_no_sorry held_guard_electric_covariance

end OPH.EinsteinBranch.PrimaryReferenceSelection
