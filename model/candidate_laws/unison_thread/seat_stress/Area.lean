import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Home 110. Assume matched readings with local gains removed, up to a
common offset. In seam order 173,171,470 the response is
(X, -X-Y, Y)/3. X is the unscaled ring 30 contrast, Y the ring 151
contrast. Fix u, v, w across the mixture. The four (X,Y) values
(0,0), (u,0), (0,v), (u,w) have probabilities 1/2-p, 1/2-p, p, p
respectively, with p=(1-f)/4 for equal-input probability f.

The proposed area is the covariance ellipse scale in this plane.
A constant normalization can be absorbed into the price. The price
tests apply if f can vary at fixed volume. They supply no volume
calibration or identification of this ellipse with a physical area.
-/

namespace Thread.Area
noncomputable section

def mean (p a b c d : ℝ) := (1/2-p)*(a+b) + p*(c+d)

def xx (p u : ℝ) := mean p 0 (u^2) 0 (u^2) - (mean p 0 u 0 u)^2
def xy (p u v w : ℝ) := mean p 0 0 0 (u*w) - mean p 0 u 0 u * mean p 0 0 v w
def yy (p v w : ℝ) := mean p 0 0 (v^2) (w^2) - (mean p 0 0 v w)^2

theorem balanced (p u v w : ℝ) :
    xx p u * yy p v w - (xy p u v w)^2 = u^2/4 * p*(1-2*p)*(v^2+w^2) := by
  unfold xx xy yy mean
  ring

/-- Sum of the three principal minors of order two. Here a,b,c
are Var X, Cov(X,Y), Var Y before the factor of one third. -/
def minors (a b c : ℝ) :=
  let m := a + 2*b + c
  ((a*m - (a+b)^2) + (a*c - b^2) + (m*c - (b+c)^2))/81

theorem projection (a b c : ℝ) : minors a b c = (a*c-b^2)/27 := by
  unfold minors
  ring

def scale (u v w : ℝ) := u^2*(v^2+w^2)/864

theorem scaleNonneg (u v w : ℝ) : 0 ≤ scale u v w :=
  div_nonneg (mul_nonneg (sq_nonneg u) (add_nonneg (sq_nonneg v) (sq_nonneg w)))
    (by norm_num)

theorem factor (u v w f : ℝ) :
    let p := (1-f)/4
    minors (xx p u) (xy p u v w) (yy p v w) = scale u v w * (1-f^2) := by
  dsimp only
  rw [projection, balanced]
  unfold scale
  ring

def area (s f : ℝ) := Real.sqrt (s * (1-f^2))

/-- No positive price carries the change in K = f log 2 between
two distinct ordered settings. This includes a degenerate ellipse. -/
theorem finitePrice {s f g k : ℝ} (hs : 0 ≤ s) (hf : 0 ≤ f) (h : f < g)
    (hk : 0 < k) :
    k * (area s g - area s f) < (g-f)*Real.log 2 := by
  have ha : area s g ≤ area s f :=
    Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left (by nlinarith) hs)
  exact lt_of_le_of_lt (mul_nonpos_of_nonneg_of_nonpos hk.le (sub_nonpos.mpr ha))
    (mul_pos (sub_pos.mpr h) (Real.log_pos (by norm_num)))

theorem slope {s f : ℝ} (hs : 0 < s) (lo : 0 < f) (hi : f < 1) :
    HasDerivAt (area s) (s * (-(2*f)) / (2 * area s f)) f := by
  have h : HasDerivAt (fun z : ℝ => s * (1-z^2)) (s * (-(2*f))) f := by
    convert ((hasDerivAt_pow 2 f).const_sub 1).const_mul s using 1
    norm_num
  exact h.sqrt (mul_pos hs (show 0 < 1-f^2 by nlinarith)).ne'

/-- Even locally no affine price of the ellipse has the slope of K. -/
theorem slopePrice {s f k : ℝ} (hs : 0 < s) (lo : 0 < f) (hi : f < 1)
    (hk : 0 < k) (offset : ℝ) :
    ¬HasDerivAt (fun z => k * area s z + offset) (Real.log 2) f := by
  intro h
  have he := h.unique (((slope hs lo hi).const_mul k).add_const offset)
  have ha : 0 < area s f := Real.sqrt_pos.mpr (mul_pos hs (by nlinarith))
  have neg : s * (-(2*f)) / (2 * area s f) < 0 :=
    div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hs (by linarith)) (by linarith)
  linarith [Real.log_pos (show (1 : ℝ) < 2 by norm_num), mul_neg_of_pos_of_neg hk neg]

assert_no_sorry balanced
assert_no_sorry projection
assert_no_sorry scaleNonneg
assert_no_sorry factor
assert_no_sorry finitePrice
assert_no_sorry slope
assert_no_sorry slopePrice

end
end Thread.Area
