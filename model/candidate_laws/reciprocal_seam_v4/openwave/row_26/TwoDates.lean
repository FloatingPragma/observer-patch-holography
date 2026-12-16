import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional inversion of signed angular moments after two translations.
Offsets and delays are in sweeps. Affine sampling and the moment identities
are hypotheses, with no identification of physical time or range.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TwoDates.lean -/

namespace ReciprocalSeam.TwoDates

/-- D is the signed rate after baseline subtraction. C is the signed
direction moment projected along e. The common gain g = k λ Q / R²
may have either sign. The spread v includes the finite bin variance. -/
theorem recover {D C : ℝ → ℝ} {a r g v : ℝ}
    (hr : 0 < r) (hg : g ≠ 0) (apart : 6 - 2*a ≠ 0)
    (rate : ∀ x ∈ ({0, 6} : Set ℝ), D x = g*(x-a))
    (moment : ∀ x ∈ ({0, 6} : Set ℝ), C x = g*((x-a)^2+v)/r) :
    D 6 - D 0 ≠ 0 ∧ C 6 - C 0 ≠ 0 ∧
    -6*D 0/(D 6 - D 0) = a ∧
    (6-2*a)*(D 6-D 0)/(C 6-C 0) = r := by
  have d : D 6 - D 0 = 6*g := by
    rw [rate 6 (by simp), rate 0 (by simp)]
    ring
  have c : C 6 - C 0 = (6-2*a)*(6*g)/r := by
    rw [moment 6 (by simp), moment 0 (by simp)]
    ring
  have nz : 6*g ≠ 0 := mul_ne_zero (by norm_num) hg
  rw [d, c, rate 0 (by simp)]
  have n := div_ne_zero (mul_ne_zero apart nz) hr.ne'
  refine ⟨nz, n, (div_eq_iff nz).mpr ?_, (div_eq_iff n).mpr ?_⟩
  · ring
  · rw [mul_div_cancel₀ _ hr.ne']

/-- Componentwise formula for the unprojected angular vector. Here u and e
are corresponding coordinates of the mask axis and the unknown direction.
The constant term b and the variance both cancel under translation. -/
theorem vectorRatio {r l g a : ℝ} (b v u e : ℝ) (hr : 0 < r)
    (hl : l ≠ 0) (hg : g ≠ 0) (apart : 6-2*a ≠ 0) :
    let C := fun x : ℝ => b + g*(3*l*e-u)*((x-a)^2+v)/(2*r)
    (C 6-C 0)/((6-2*a)*(6*g*l)) = (3*e-u/l)/(2*r) := by
  dsimp
  have hn : 6*g*l ≠ 0 := mul_ne_zero (mul_ne_zero (by norm_num) hg) hl
  apply (div_eq_iff (mul_ne_zero apart hn)).mpr
  have := hr.ne'
  field_simp
  ring

/-- Two labelled appointments determine the affine clock. Pooling the slots
with the opposite weights erases its spacing T at unchanged age W. -/
theorem clock (T W x g : ℝ) :
    let a := 15*T/32-W
    let b := 17*T/32-W
    16*(b-a) = T ∧ (15*b-17*a)/2 = W ∧
    17/32*g*(x-a) - 15/32*g*(x-b) = g*(W+x)/16 := by
  dsimp
  exact ⟨by ring, by ring, by ring⟩

assert_no_sorry recover
assert_no_sorry vectorRatio
assert_no_sorry clock

end ReciprocalSeam.TwoDates
