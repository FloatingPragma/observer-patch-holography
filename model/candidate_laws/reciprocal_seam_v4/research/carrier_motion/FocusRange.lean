import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Irrational
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two conditional colour comparisons. Only the contrast is signed.
The observation of the pilot matrix, the filter implementation and the
active clock calibration are separate premises. -/

namespace ReciprocalSeamV4.FocusRange
open scoped InnerProductSpace

section Metric

variable {ι V : Type*} [Fintype ι] [NormedAddCommGroup V] [InnerProductSpace ℝ V]

def centre (w : ι → ℝ) (x : ι → V) : V := ∑ i, w i • x i

def excess (w : ι → ℝ) (x : ι → V) : ℝ :=
  (∑ i, w i * ‖x i‖^2) - ‖centre w x‖^2

/-- An idle-normalized real contrast need not be a probability. -/
theorem rangeIdentity (w : ι → ℝ) (x : ι → V) (y : V) (mass : ∑ i, w i = 1) :
    ∑ i, w i * ‖x i - y‖^2 = ‖centre w x - y‖^2 + excess w x := by
  simp only [norm_sub_sq_real, mul_add, mul_sub, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, ← Finset.sum_mul, mass, one_mul]
  simp only [excess, centre, sum_inner, real_inner_smul_left]
  simp_rw [show ∀ i, w i * (2 * ⟪x i, y⟫_ℝ) = 2 * (w i * ⟪x i, y⟫_ℝ) by
    intro i; ring]
  rw [← Finset.mul_sum]
  ring

/-- Independent copies on the same calibrated station survey. -/
theorem pairIdentity (w z : ι → ℝ) (x : ι → V)
    (mw : ∑ i, w i = 1) (mz : ∑ i, z i = 1) :
    (∑ j, z j * ∑ i, w i * ‖x i - x j‖^2) =
    ‖centre w x - centre z x‖^2 + excess w x + excess z x := by
  simp_rw [fun j => rangeIdentity w x (x j) mw, mul_add]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, mz, one_mul]
  simp_rw [fun j => norm_sub_rev (centre w x) (x j)]
  rw [rangeIdentity z x (centre w x) mz, norm_sub_rev]
  ring

theorem pointTest (w : ι → ℝ) (x : ι → V) (mass : ∑ i, w i = 1) :
    (∑ j, w j * ∑ i, w i * ‖x i - x j‖^2) = 0 ↔ excess w x = 0 := by
  rw [pairIdentity w w x mass mass, sub_self, norm_zero]
  constructor <;> intro h <;> linarith

end Metric

/-- In this two-plane frame, rational excess coefficients cannot
cancel the irrational part of the contact unit. -/
theorem rationalLevels (a h : ℚ) (q : ℝ) (irr : Irrational q)
    (zero : (1+q)*a - q*((h : ℝ) - (h : ℝ)^2) = 0) : h=0 ∨ h=1 := by
  have z : (a : ℝ) + q * ↑(a-(h-h^2)) = 0 := by
    push_cast
    linarith
  have coeff : a-(h-h^2) = 0 := by
    by_contra ne
    exact ((irr.mul_ratCast ne).ratCast_add a).ne_zero z
  rw [coeff, Rat.cast_zero, mul_zero, add_zero] at z
  have za : a = 0 := by exact_mod_cast z
  have product : h*(h-1) = 0 := by linarith
  rw [mul_eq_zero, sub_eq_zero] at product
  exact product

theorem calibratedIrrational : Irrational (1 / Real.sqrt 5) := by
  rw [one_div]
  exact Irrational.inv (by norm_num)

/-- For any specified three coefficients and second moment one can
solve for the signed contributions at A,B,C,D,F. The coefficient
differences are in the BA, BC, BF basis. -/
theorem fiveSites (a b c m L : ℝ) (nonzero : L ≠ 0) :
    ∃ A B C D F : ℝ, A+B+C+D+F = 1 ∧ A-D = a ∧ C+D = b ∧
      F = c ∧ A+C+L*D+F = m := by
  let d := (m-a-b-c)/L
  have hd : L*d = m-a-b-c := mul_div_cancel₀ _ nonzero
  refine ⟨a+d,1-a-b-c-d,b-d,d,c,?_,?_,?_,rfl,?_⟩
  all_goals linarith

/-- Seven possible nonconstant assignments on the tetrahedron once
the level at B is set to zero. No assignment fits the extra point. -/
theorem noTwoPlanes (a b c t : ℝ) (ha : a=0 ∨ a=1) (hb : b=0 ∨ b=1)
    (hc : c=0 ∨ c=1) (live : a+b+c ≠ 0) (lo : 26/100 < t) (hi : t < 27/100) :
    let h := 4*t*a+2*t*b-t*c
    h < -4/100 ∨ (4/100 < h ∧ h < 96/100) ∨ 104/100 < h := by
  dsimp only
  rcases ha with rfl|rfl <;> rcases hb with rfl|rfl <;> rcases hc with rfl|rfl
  all_goals first | solve | exfalso; apply live; ring
                  | solve | left; linarith
                  | solve | right; right; linarith
                  | solve | right; left; constructor <;> linarith
set_option maxHeartbeats 800000 in
/-- The calibrated real matrix, multiplied by 64. The constant scale
can be absorbed into the right side. The last row fixes the phase. -/
theorem responseOnto (y0 y1 y2 y3 y4 y5 y6 y7 y8 y9 : ℝ) :
    ∃ x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 : ℝ,
      26*x0 = y0 ∧
      -7*x1-17*x6 = y1 ∧
      -2*x2+10*x7 = y2 ∧
      -2*x3+10*x8 = y3 ∧
      3*x4+11*x9 = y4 ∧
      4*x0-5*x1+4*x2+6*x3-x4+6*x5-x6+6*x7-4*x8+5*x9 = y5 ∧
      10*x0-6*x1-10*x2-2*x3+4*x4+2*x5+4*x6-2*x7+10*x8+6*x9 = y6 ∧
      4*x2-6*x3+6*x7+4*x8 = y7 ∧
      2*x1+10*x4-10*x6+2*x9 = y8 ∧
      17*x1-10*x2-10*x3-11*x4+26*x5-7*x6-2*x7-2*x8+3*x9 = y9 := by
  refine ⟨
    (208*y0)/5408,
    (153*y0-163*y1+255*y2+391*y3+221*y4-187*y5-323*y6-323*y7+119*y8+68*y9)/5408,
    (40*y0-80*y1-384*y2+160*y3+240*y5-200*y6+320*y7+60*y8-40*y9)/5408,
    (40*y0-80*y1+240*y2+576*y3+240*y5-200*y6-720*y7+60*y8-40*y9)/5408,
    (-99*y0-231*y1-165*y2-253*y3-247*y4+121*y5+209*y6+209*y7+495*y8-44*y9)/5408,
    (-130*y0-130*y1-286*y2-78*y3-338*y4+390*y5+182*y6+182*y7+182*y8+104*y9)/5408,
    (-63*y0-251*y1-105*y2-161*y3-91*y4+77*y5+133*y6+133*y7-49*y8-28*y9)/5408,
    (8*y0-16*y1+464*y2+32*y3+48*y5-40*y6+64*y7+12*y8-8*y9)/5408,
    (8*y0-16*y1+48*y2+656*y3+48*y5-40*y6-144*y7+12*y8-8*y9)/5408,
    (27*y0+63*y1+45*y2+69*y3+559*y4-33*y5-57*y6-57*y7-135*y8+12*y9)/5408,
    ?_⟩
  refine ⟨?_,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> ring

/-- The measured pilot and the quadratic map bound the norm of the
unnormalized launch on the product of two balls. The second receiver
retains half the idle intensity. -/
theorem idleLower (u d e : ℝ) (pos : 0 < u)
    (hd : 0 ≤ d ∧ d ≤ 4/100) (he : 0 ≤ e ∧ e ≤ 4/100)
    (upper : u ≤ 643/100+38*d+31*e+6*d^2+4*e^2) :
    14/1000 < 1/(2*(13/32)*u^2) := by
  have ud : d^2 ≤ (4/100:ℝ)^2 := by nlinarith [hd.1, hd.2]
  have ue : e^2 ≤ (4/100:ℝ)^2 := by nlinarith [he.1, he.2]
  have cap : u ≤ 9206/1000 := by linarith [hd.2, he.2]
  have pos2 : 0 < 2*(13/32:ℝ)*u^2 := by nlinarith [sq_pos_of_pos pos]
  rw [lt_div_iff₀ pos2]
  nlinarith

theorem resolved (x y z : ℝ)
    (hx : x^2 ≤ (2/100:ℝ)^2) (hy : y^2 ≤ (2/100:ℝ)^2)
    (hz : z^2 ≤ (2/100:ℝ)^2) :
    x^2+y^2+z^2 < (4/100:ℝ)^2 ∧ 2*(4/1000:ℝ) < 1/100 := by
  constructor <;> linarith

assert_no_sorry idleLower
assert_no_sorry resolved
assert_no_sorry rangeIdentity
assert_no_sorry pairIdentity
assert_no_sorry pointTest
assert_no_sorry rationalLevels
assert_no_sorry calibratedIrrational
assert_no_sorry fiveSites
assert_no_sorry noTwoPlanes
assert_no_sorry responseOnto

end ReciprocalSeamV4.FocusRange
