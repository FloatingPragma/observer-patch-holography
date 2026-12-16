import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of six projections of the same bivector. The physical
identification of the three readings and their calibrations is an input.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TurnedScreen.lean -/

namespace ReciprocalSeam.TurnedScreen

noncomputable section

/-- For w = u × v the two oriented parallelogram areas obtained by
projecting to (X,Y+Z) and (X,Y-Z) are w_z - w_y and w_z + w_y. -/
theorem projected (x y z X Y Z : ℝ) :
    x*(Y+Z) - X*(y+z) = (x*Y-y*X) - (z*X-x*Z) ∧
    x*(Y-Z) - X*(y-z) = (x*Y-y*X) + (z*X-x*Z) := by
  constructor <;> ring

/-- A single pair sees only the two transverse components of w. -/
def pair (a b y z : ℝ) := a*(z-y)^2 + b*(z+y)^2

/-- Even arbitrary signed coefficients on one pair miss the axial test. -/
theorem single {a b k : ℝ}
    (fit : ∀ x y z : ℝ, pair a b y z = k*(x^2+y^2+z^2)) : k = 0 := by
  simpa [pair] using (fit 1 0 0).symm

theorem cycle (x y z : ℝ) :
    pair 1 1 y z + pair 1 1 z x + pair 1 1 x y = 4*(x^2+y^2+z^2) := by
  unfold pair
  ring

/-- Equality of the three unaveraged forms forces them all to vanish.
The coefficients may differ between orientations. -/
theorem agreement {a b c d e f : ℝ}
    (xy : ∀ x y z : ℝ, pair a b y z = pair c d z x)
    (yz : ∀ x y z : ℝ, pair c d z x = pair e f x y) (x y z : ℝ) :
    pair a b y z = 0 ∧ pair c d z x = 0 ∧ pair e f x y = 0 := by
  have h : pair a b y z = 0 := by
    rw [xy 0 y z, yz 0 0 z]
    simp [pair]
  exact ⟨h, (xy x y z).symm.trans h, (yz x y z).symm.trans ((xy x y z).symm.trans h)⟩

/-- Within these six squared projections, isotropy fixes every weight.
The axial and three diagonal checks suffice. -/
theorem weights {a b c d e f k : ℝ}
    (fit : ∀ x y z : ℝ,
      pair a b y z + pair c d z x + pair e f x y = k*(x^2+y^2+z^2)) :
    a = k/4 ∧ b = k/4 ∧ c = k/4 ∧ d = k/4 ∧ e = k/4 ∧ f = k/4 := by
  have hx := fit 1 0 0
  have hy := fit 0 1 0
  have hz := fit 0 0 1
  have hxy := fit 1 1 0
  have hyz := fit 0 1 1
  have hzx := fit 1 0 1
  unfold pair at hx hy hz hxy hyz hzx
  clear fit
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

assert_no_sorry projected
assert_no_sorry single
assert_no_sorry cycle
assert_no_sorry agreement
assert_no_sorry weights

end
end ReciprocalSeam.TurnedScreen
