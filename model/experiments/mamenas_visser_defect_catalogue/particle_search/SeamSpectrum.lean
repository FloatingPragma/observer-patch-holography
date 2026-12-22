import Mathlib.Tactic

namespace OPH.MamenasVisser

def SeamLevel (r x : ℝ) : Prop := x = -r ∨ x = -1 ∨ x = 0 ∨ x = 1 ∨ x = r

private theorem golden_square_facts :
    let r := (3 + Real.sqrt 5) / 2
    r^2 = 3*r - 1 ∧ 5/2 < r ∧ r < 8/3 := by
  dsimp
  have square := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)
  have pos := Real.sqrt_nonneg (5 : ℝ)
  have lo : 2 < Real.sqrt 5 := by nlinarith
  have hi : Real.sqrt 5 < 7/3 := by nlinarith
  constructor
  · nlinarith
  · constructor <;> linarith

private theorem reflected_level {r x : ℝ} (hx : SeamLevel r x) : SeamLevel r (-x) := by
  rcases hx with h|h|h|h|h <;> subst x <;> simp [SeamLevel]

private theorem outer_gap_upper {r x y z : ℝ} (hr : 2 < r) (square : r^2 = 3*r-1)
    (hx : SeamLevel r x) (hy : SeamLevel r y) (hz : SeamLevel r z) (hxy : x < y) :
    z-x ≤ (1+r)*(y-x) := by
  have top : z ≤ r := by rcases hz with h|h|h|h|h <;> linarith
  have positive : 0 ≤ 1+r := by linarith
  by_cases left : x = -r
  · subst x
    have first : -1 ≤ y := by rcases hy with h|h|h|h|h <;> linarith
    have gap : r-1 ≤ y-(-r) := by linarith
    nlinarith only [top, square, hr, mul_le_mul_of_nonneg_left gap positive]
  · have low : -1 ≤ x := by rcases hx with h|h|h|h|h <;> first | contradiction | linarith
    have gap : 1 ≤ y-x := by
      rcases hx with h|h|h|h|h <;> rcases hy with k|k|k|k|k <;> linarith
    linarith only [top, low, mul_le_mul_of_nonneg_left gap positive]

/-- For any three distinct ordered seam levels the ratio of the outer gap to
the lower gap lies between 4-r and 1+r. The duplicated zero level changes
the number of preparations, while giving identical measured gaps. -/
theorem ordered_seam_gaps (x y z : ℝ) :
    let r := (3 + Real.sqrt 5) / 2
    SeamLevel r x → SeamLevel r y → SeamLevel r z → x < y → y < z →
    (4-r)*(y-x) ≤ z-x ∧ z-x ≤ (1+r)*(y-x) := by
  have facts := golden_square_facts
  dsimp only at facts ⊢
  generalize hr : (3 + Real.sqrt 5) / 2 = r at facts ⊢
  rcases facts with ⟨square, lo, hi⟩
  intro hx hy hz hxy hyz
  have gt : 2 < r := by linarith
  refine ⟨?_, outer_gap_upper gt square hx hy hz hxy⟩
  have reversed := outer_gap_upper gt square (reflected_level hz) (reflected_level hy)
    (reflected_level hx) (neg_lt_neg hyz)
  have balance : y-x ≤ r*(z-y) := by linarith only [reversed]
  have scaled := mul_le_mul_of_nonneg_left balance (by linarith : 0 ≤ 3-r)
  calc
    (4-r)*(y-x) = (y-x)+(3-r)*(y-x) := by ring
    _ ≤ (y-x)+(3-r)*(r*(z-y)) := add_le_add le_rfl scaled
    _ = z-x := by rw [← mul_assoc, show (3-r)*r = 1 by nlinarith only [square]]; ring

/-- A common energy zero and positive clock calibration preserve the gap
bound for the same three readouts in calibrated units. -/
theorem calibrated_upper (x y z bound scale offset : ℝ) (positive : 0 < scale)
    (spacing : z-x ≤ bound*(y-x)) :
    (scale*z+offset)-(scale*x+offset) ≤
      bound*((scale*y+offset)-(scale*x+offset)) := by
  nlinarith only [mul_le_mul_of_nonneg_left spacing positive.le]

end OPH.MamenasVisser
