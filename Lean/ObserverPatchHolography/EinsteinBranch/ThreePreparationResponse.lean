import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
# One sharp equal-energy comparison on three preparations

The enrolled sources have measured excess energies 0, 1 and 4 in ordinary-source
units. The detector is identical on every run and the source selector is hidden
from it. Raw conditional score means may be arbitrary. Randomization with the
declared probabilities gives their usual affine average. No geometric
interpretation of the score, observer clock, or field equation is assumed.
-/

namespace OPH.EinsteinBranch.ThreePreparationResponse

/-- The balance of the lottery is assigned to the blank. -/
structure Lottery where
  ordinary : ℝ
  doubled : ℝ
  ordinary_nonneg : 0 ≤ ordinary
  doubled_nonneg : 0 ≤ doubled
  total_le : ordinary + doubled ≤ 1

def energy (p : Lottery) : ℝ := p.ordinary + 4 * p.doubled

def score (p : Lottery) (blank ordinary doubled : ℝ) : ℝ :=
  (1 - p.ordinary - p.doubled) * blank + p.ordinary * ordinary + p.doubled * doubled

def ordinaryOnly : Lottery := ⟨1, 0, by norm_num, by norm_num, by norm_num⟩

noncomputable def matched : Lottery := ⟨0, 1/4, by norm_num, by norm_num, by norm_num⟩

/-- Difference between one doubled pulse in four trials and the ordinary pulse. -/
noncomputable def contrast (b o d : ℝ) : ℝ := (3*b + d)/4 - o

theorem calibration (b o d : ℝ) :
    energy matched = energy ordinaryOnly ∧
    score matched b o d - score ordinaryOnly b o d = contrast b o d := by
  constructor
  · norm_num [energy, matched, ordinaryOnly]
  · unfold score matched ordinaryOnly contrast
    ring

/-- Every possible failure of energy sufficiency is proportional to the one
measured contrast. The proportionality is a difference of probabilities. -/
theorem difference (p q : Lottery) (b o d : ℝ) (h : energy p = energy q) :
    score p b o d - score q b o d =
      (q.ordinary - p.ordinary) * contrast b o d := by
  unfold energy at h
  unfold score contrast
  linear_combination ((d-b)/4) * h

theorem upper (p q : Lottery) (b o d : ℝ) (h : energy p = energy q) :
    |score p b o d - score q b o d| ≤ |contrast b o d| := by
  have pr := p.total_le
  have qr := q.total_le
  have hp := p.ordinary_nonneg
  have hq := q.ordinary_nonneg
  have sp := p.doubled_nonneg
  have sq := q.doubled_nonneg
  have one : |q.ordinary - p.ordinary| ≤ 1 := abs_le.mpr ⟨by linarith, by linarith⟩
  rw [difference p q b o d h, abs_mul]
  simpa using mul_le_mul_of_nonneg_right one (abs_nonneg (contrast b o d))

/-- The chosen pair ATTAINS the largest absolute discrepancy among all
equal-mean-energy lotteries, including arbitrary real selector weights. -/
theorem sharp (b o d : ℝ) :
    IsGreatest {m : ℝ | ∃ p q : Lottery, energy p = energy q ∧
      m = |score p b o d - score q b o d|} |contrast b o d| := by
  constructor
  · exact ⟨matched, ordinaryOnly, (calibration b o d).1,
      congrArg abs (calibration b o d).2.symm⟩
  · rintro m ⟨p,q,h,rfl⟩
    exact upper p q b o d h

/-- A successful comparison predicts every enrolled lottery using only its
mean energy and the blank and ordinary score calibrations. -/
theorem closes (b o d : ℝ) (h : contrast b o d = 0) (p : Lottery) :
    score p b o d = b + (o-b) * energy p := by
  unfold score energy
  unfold contrast at h
  linear_combination (4*p.doubled) * h

assert_no_sorry sharp
assert_no_sorry closes

end OPH.EinsteinBranch.ThreePreparationResponse
