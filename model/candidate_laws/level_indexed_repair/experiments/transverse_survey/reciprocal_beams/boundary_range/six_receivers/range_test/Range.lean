import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.SixReceiverRanges

/-- The reciprocal squared ranges of a common Euclidean realization. -/
def rangeSq {n : ℕ} (x y : Fin n → ℝ) : ℝ := ∑ k, (x k - y k)^2

/-- The six pair readings on one star determine its squared mean-value
residual in every finite Cartesian dimension. -/
theorem star_residual {n : ℕ} (x p q y : Fin n → ℝ) :
    ∑ k, (3*x k - p k - q k - y k)^2 =
      3*(rangeSq x p + rangeSq x q + rangeSq x y) -
        rangeSq p q - rangeSq p y - rangeSq q y := by
  calc
    _ = ∑ k, (3*((x k-p k)^2 + (x k-q k)^2 + (x k-y k)^2) -
          (p k-q k)^2 - (p k-y k)^2 - (q k-y k)^2) := by
        apply Finset.sum_congr rfl
        intro k _
        ring
    _ = _ := by simp only [rangeSq, Finset.sum_sub_distrib, ← Finset.mul_sum,
                             Finset.sum_add_distrib]

/-- Squared outward displacements minus squared rim displacements in one
coordinate, with the outward terminals given by the mean-value equation. -/
def excess (a b c d e f : ℝ) : ℝ :=
  (2*a-f-b)^2 + (2*b-a-c)^2 + (2*c-b-d)^2 + (2*d-c-e)^2 +
  (2*e-d-f)^2 + (2*f-e-a)^2 -
  ((a-b)^2 + (b-c)^2 + (c-d)^2 + (d-e)^2 + (e-f)^2 + (f-a)^2)

/-- Error in the held far arm at the harmonic terminal g = 3d-c-e.
The square identity provides a quantitative bound even with a nonzero rim excess. -/
theorem held_residual (a b c d e f : ℝ) :
    (5*a-3*b-c+3*d-e-3*f)^2 ≤ (17/2 : ℝ)*excess a b c d e f := by
  let x := a+d-b-e
  let z := c+f-a-d
  let t := a-b+c-d+e-f
  have cert :
      34*excess a b c d e f - 4*(5*a-3*b-c+3*d-e-3*f)^2 =
        51*(x+z)^2 + (x-z-8*t)^2 := by
    unfold excess x z t
    ring
  linarith only [cert, sq_nonneg (x+z), sq_nonneg (x-z-8*t)]

/-- With all terminals harmonic, the sum of the coordinate excesses is the
directly measurable six-spoke length balance. The held squared range needs
only three measured near ranges. Zero balance allows a degenerate triangle. -/
theorem held_range {n : ℕ} (a b c d e f y : Fin n → ℝ)
    (balance : ∑ k, excess (a k) (b k) (c k) (d k) (e k) (f k) = 0)
    (terminal : ∑ k, (3*d k-c k-e k-y k)^2 = 0) :
    rangeSq a y = 9*(2*(rangeSq a b + rangeSq a f) - rangeSq b f) := by
  have localExcess (k : Fin n) : 0 ≤ excess (a k) (b k) (c k) (d k) (e k) (f k) := by
    have bound := held_residual (a k) (b k) (c k) (d k) (e k) (f k)
    linarith only [bound, sq_nonneg (5*a k-3*b k-c k+3*d k-e k-3*f k)]
  have localRange (k : Fin n) :
      (a k-y k)^2 = 9*(2*((a k-b k)^2 + (a k-f k)^2) - (b k-f k)^2) := by
    have he := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => localExcess i)).mp
      balance k (Finset.mem_univ _)
    have ht := (Finset.sum_eq_zero_iff_of_nonneg
      (fun i _ => sq_nonneg (3*d i-c i-e i-y i))).mp terminal k (Finset.mem_univ _)
    have bound := held_residual (a k) (b k) (c k) (d k) (e k) (f k)
    rw [he, mul_zero] at bound
    have hr := sq_eq_zero_iff.mp (le_antisymm bound (sq_nonneg _))
    have hy := sq_eq_zero_iff.mp ht
    rw [show y k = -5*a k+3*b k+3*f k by linarith only [hr, hy]]
    ring
  calc
    rangeSq a y = ∑ k, 9*(2*((a k-b k)^2 + (a k-f k)^2) - (b k-f k)^2) :=
      Finset.sum_congr rfl (fun k _ => localRange k)
    _ = _ := by simp only [rangeSq, ← Finset.mul_sum, Finset.sum_sub_distrib,
                             Finset.sum_add_distrib]


/-- With the balanced rim arms, the fourth squared range is a linear
combination of two far-arm readings and a near diagonal. -/
theorem held_range_from_arms (u v : ℝ) :
    (3*u+3*v)^2 = 2*((u+2*v)^2+(2*u+v)^2) - (u-v)^2 := by ring

/-- If the calibrated squared ranges each have absolute error at most e,
the three-term prediction has absolute error at most 5e. -/
theorem held_error (a b c e : ℝ) (ha : |a| ≤ e) (hb : |b| ≤ e) (hc : |c| ≤ e) :
    |2*(a+b)-c| ≤ 5*e := by
  obtain ⟨al, au⟩ := abs_le.mp ha
  obtain ⟨bl, bu⟩ := abs_le.mp hb
  obtain ⟨cl, cu⟩ := abs_le.mp hc
  apply abs_le.mpr
  constructor <;> linarith


/-- Four times the squared area of the near triangle, expressed in three
rim readings: a = |u|², b = |v|², c = |u+v|². -/
noncomputable def areaGram (a b c : ℝ) := a*b-((c-a-b)/2)^2

/-- Exact finite difference about the midpoint. The same coefficients
give the tangent comparison for any differentiable common geometry. -/
theorem area_contrast (a b c x y z : ℝ) :
    areaGram (a+x/2) (b+y/2) (c+z/2) -
        areaGram (a-x/2) (b-y/2) (c-z/2) =
      ((b+c-a)*x + (a+c-b)*y + (a+b-c)*z)/2 := by
  unfold areaGram
  ring

theorem equal_rim_contrast (s x y z : ℝ) :
    areaGram (s+x/2) (s+y/2) (s+z/2) - areaGram (s-x/2) (s-y/2) (s-z/2) =
      s*(x+y+z)/2 := by
  rw [area_contrast]
  ring


/-- Squared-side differences control the shape correction when a source
changes the relative frequencies of distinct preparations. -/
theorem shape_identity (a b c area : ℝ) (h : 4*area^2 = areaGram a b c) :
    (a+b+c)^2 - 48*area^2 = 2*((a-b)^2+(b-c)^2+(c-a)^2) := by
  unfold areaGram at h
  nlinarith only [h]

end OPH.SixReceiverRanges
