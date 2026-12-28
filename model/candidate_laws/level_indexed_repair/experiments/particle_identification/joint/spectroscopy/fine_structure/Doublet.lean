import Mathlib.Tactic

namespace OPH.OpticalDoublet

/-- A strict diameter bound; no assumption on the shape of a window is needed. -/
def Narrow (W : Set ℝ) (d : ℝ) : Prop :=
  ∀ ⦃x y : ℝ⦄, x ∈ W → y ∈ W → |x - y| < d

theorem interval_narrow {lo hi d : ℝ} (width : hi - lo < d) :
    Narrow (Set.Icc lo hi) d := by
  rintro x y ⟨xl, xh⟩ ⟨yl, yh⟩
  exact abs_lt.mpr ⟨by linarith, by linarith⟩

/-- The l = 1 centered branches have pairwise separations of at least |a|,
including for reversed coupling. -/
theorem pair_gaps {s : ℝ} (hs : 1 ≤ s) (a : ℝ) :
    |a| ≤ |s*a - (-a)| ∧ |a| ≤ |s*a - (-(s+1)*a)| ∧ |a| ≤ |-a - (-(s+1)*a)| := by
  have scale (k : ℝ) (hk : 1 ≤ k) : |a| ≤ |k*a| := by
    rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ k)]
    nlinarith only [mul_nonneg (sub_nonneg.mpr hk) (abs_nonneg a)]
  have xy : s*a - (-a) = (s+1)*a := by ring
  have xz : s*a - (-(s+1)*a) = (2*s+1)*a := by ring
  have yz : -a - (-(s+1)*a) = s*a := by ring
  rw [xy, xz, yz]
  exact ⟨scale _ (by linarith), scale _ (by linarith), scale _ hs⟩

private theorem cannot_cover_three {L R : Set ℝ} {d x y z : ℝ}
    (left : Narrow L d) (right : Narrow R d)
    (xy : d ≤ |x-y|) (xz : d ≤ |x-z|) (yz : d ≤ |y-z|)
    (hx : x ∈ L ∪ R) (hy : y ∈ L ∪ R) (hz : z ∈ L ∪ R) : False := by
  rcases hx with hx | hx <;> rcases hy with hy | hy <;> rcases hz with hz | hz
  all_goals first
    | exact (not_lt_of_ge xy) (left hx hy)
    | exact (not_lt_of_ge xz) (left hx hz)
    | exact (not_lt_of_ge yz) (left hy hz)
    | exact (not_lt_of_ge xy) (right hx hy)
    | exact (not_lt_of_ge xz) (right hx hz)
    | exact (not_lt_of_ge yz) (right hy hz)

/-- If the middle branch is observed, its distance from zero bounds |a|
from below. The three branch separations then exceed either window's width. -/
theorem missed_branch {L R : Set ℝ} {s a d : ℝ}
    (hs : 1 ≤ s) (left : Narrow L d) (right : Narrow R d)
    (offCenter : ∀ x ∈ L ∪ R, d ≤ |x|) :
    s*a ∉ L ∪ R ∨ -a ∉ L ∪ R ∨ -(s+1)*a ∉ L ∪ R := by
  by_cases hx : s*a ∈ L ∪ R
  · by_cases hy : -a ∈ L ∪ R
    · right; right; intro hz
      have large : d ≤ |a| := by simpa only [abs_neg] using offCenter (-a) hy
      obtain ⟨xy,xz,yz⟩ := pair_gaps hs a
      exact cannot_cover_three left right (large.trans xy) (large.trans xz)
        (large.trans yz) hx hy hz
    · exact Or.inr (Or.inl hy)
  · exact Or.inl hx

/-- Statistical weights require complete, calibrated multiplet sampling.
The smaller extreme branch has weight 1/9 at s = 1. -/
theorem branch_weights {s : ℝ} (hs : 1 ≤ s) :
    1/9 ≤ (2*s-1)/(3*(2*s+1)) ∧
    (2*s-1)/(3*(2*s+1)) ≤ 1/3 ∧
    (1:ℝ)/3 ≤ (2*s+3)/(3*(2*s+1)) := by
  have den : 0 < 3*(2*s+1) := by linarith
  exact ⟨(le_div_iff₀ den).mpr (by linarith), (div_le_iff₀ den).mpr (by linarith),
    (le_div_iff₀ den).mpr (by linarith)⟩

/-- Intensity registered outside the selected windows. -/
noncomputable def outside (W : Set ℝ) (x intensity : ℝ) : ℝ := by
  classical
  exact if x ∈ W then 0 else intensity

private theorem outside_nonneg (W : Set ℝ) (x : ℝ) {w : ℝ} (hw : 0 ≤ w) :
    0 ≤ outside W x w := by
  classical
  by_cases hx : x ∈ W <;> simp [outside,hx,hw]

noncomputable def highOutside (W : Set ℝ) (s a : ℝ) : ℝ :=
  outside W (s*a) ((2*s+3)/(3*(2*s+1))) + outside W (-a) (1/3) +
    outside W (-(s+1)*a) ((2*s-1)/(3*(2*s+1)))

theorem high_outside_floor {L R : Set ℝ} {s a d : ℝ} (hs : 1 ≤ s)
    (left : Narrow L d) (right : Narrow R d) (offCenter : ∀ x ∈ L ∪ R, d ≤ |x|) :
    1/9 ≤ highOutside (L ∪ R) s a := by
  classical
  obtain ⟨low, _, up⟩ := branch_weights hs
  have big := outside_nonneg (L ∪ R) (s*a) (show 0 ≤ (2*s+3)/(3*(2*s+1)) by linarith)
  have mid := outside_nonneg (L ∪ R) (-a) (show (0:ℝ) ≤ 1/3 by norm_num)
  have small := outside_nonneg (L ∪ R) (-(s+1)*a) (show 0 ≤ (2*s-1)/(3*(2*s+1)) by linarith)
  unfold highOutside
  rcases missed_branch hs left right offCenter (a := a) with hx | hy | hz
  · rw [show outside (L ∪ R) (s*a) _ = _ from if_neg hx]
    linarith only [up, mid, small]
  · rw [show outside (L ∪ R) (-a) _ = _ from if_neg hy]
    linarith only [big, small]
  · rw [show outside (L ∪ R) (-(s+1)*a) _ = _ from if_neg hz]
    linarith only [big, mid, low]

/-- A scalar contributes at the center with its whole weight. Each admitted
higher multiplet contributes at least a ninth; other outside light is nonnegative. -/
theorem mixture_floor {ι : Type*} (modes : Finset ι) (w spin coupling : ι → ℝ)
    {L R : Set ℝ} {d scalar other : ℝ} (hd : 0 < d)
    (left : Narrow L d) (right : Narrow R d) (offCenter : ∀ x ∈ L ∪ R, d ≤ |x|)
    (weights : ∀ i ∈ modes, 0 ≤ w i) (selected : ∀ i ∈ modes, 1 ≤ spin i)
    (nonnegScalar : 0 ≤ scalar) (nonnegOther : 0 ≤ other) :
    ((∑ i ∈ modes, w i) + scalar) / 9 ≤ outside (L ∪ R) 0 scalar +
      (∑ i ∈ modes, w i * highOutside (L ∪ R) (spin i) (coupling i)) + other := by
  classical
  have miss : (0:ℝ) ∉ L ∪ R := by
    intro hz
    simpa only [abs_zero, not_le.mpr hd] using offCenter 0 hz
  have direct : outside (L ∪ R) 0 scalar = scalar := by simp [outside, miss]
  have total : (∑ i ∈ modes, w i) * (1/9) ≤
      ∑ i ∈ modes, w i * highOutside (L ∪ R) (spin i) (coupling i) := by
    rw [Finset.sum_mul]
    exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (high_outside_floor (selected i hi) left right offCenter) (weights i hi)
  rw [direct]
  linarith only [total, nonnegScalar, nonnegOther]

end OPH.OpticalDoublet
