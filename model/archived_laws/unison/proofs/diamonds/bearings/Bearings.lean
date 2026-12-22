import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Two stations with a common conformal clock. All lengths are in units of
the last of the two time increments. The threshold data are checked separately. -/

open scoped RealInnerProductSpace
namespace Proofs.Bearings

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem near (x u : E) (r t k : ℝ)
    (hr : 0 ≤ r) (hr' : r ≤ 1) (hk : 0 ≤ k)
    (hx : ‖x - r • u‖ ≤ t) (hu : ⟪x,u⟫ ≤ ‖x‖*k) :
    ‖x‖ ≤ t+k := by
  have h := real_inner_le_norm x (x - r • u)
  rw [inner_sub_right, real_inner_self_eq_norm_sq, real_inner_smul_right] at h
  have q := mul_le_mul_of_nonneg_left hx (norm_nonneg x)
  have a := mul_le_mul_of_nonneg_left hu hr
  have b := mul_le_mul_of_nonneg_right hr' (mul_nonneg (norm_nonneg x) hk)
  by_contra! bad
  have pos : 0 < ‖x‖ := by linarith [norm_nonneg (x - r • u)]
  nlinarith [mul_lt_mul_of_pos_left bad pos]

/-- k is the length of the mean unit ray. x is B− relative to C. -/
theorem project (x u v w : E) (a b c t k : ℝ)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1)
    (hc : 0 ≤ c) (hc' : c ≤ 1) (hk : 0 ≤ k)
    (h : ‖u+v+w‖ ≤ 3*k)
    (hu : ‖x-a • u‖ ≤ t) (hv : ‖x-b • v‖ ≤ t) (hw : ‖x-c • w‖ ≤ t) :
    ‖x‖ ≤ t+k := by
  have e := (real_inner_le_norm x (u+v+w)).trans
    (mul_le_mul_of_nonneg_left h (norm_nonneg x))
  rw [inner_add_right, inner_add_right] at e
  by_cases p : ⟪x,u⟫ ≤ ‖x‖*k
  · exact near x u a t k ha ha' hk hu p
  by_cases q : ⟪x,v⟫ ≤ ‖x‖*k
  · exact near x v b t k hb hb' hk hv q
  exact near x w c t k hc hc' hk hw (by linarith)

/-- The chord between the two ends at B. Order the radii s ≤ r. -/
theorem chord (r s g d : ℝ) (hs : 0 ≤ s) (hsr : s ≤ r) (hr : r ≤ 1)
    (hd : d^2 = r^2+s^2-2*r*s*g) (wide : 1 < d) :
    d^2 ≤ 2-2*g := by
  have hr0 := hs.trans hsr
  have p := mul_le_mul_of_nonneg_left hsr hs
  have q : r^2 ≤ 1 := by nlinarith
  have pos : 0 ≤ r*s := mul_nonneg hr0 hs
  have m : r*s ≤ 1 := by nlinarith [mul_le_mul_of_nonneg_left hsr hr0]
  have h : 0 < 1-2*g := by
    by_contra! bad
    nlinarith [mul_nonpos_of_nonneg_of_nonpos pos bad]
  nlinarith [mul_le_mul_of_nonneg_right m h.le]

omit [InnerProductSpace ℝ E] in
/-- k² is fixed by the mean of three pairwise dot products at C.
d is the distance B− to B+. -/
theorem separate (x y : E) (t k mean r s g : ℝ)
    (hk : k ≤ 1) (hm : 3*k^2 = 1+2*mean)
    (hx : ‖x‖ ≤ t+k) (hy : t+2 < ‖y‖)
    (hs : 0 ≤ s) (hsr : s ≤ r) (hr : r ≤ 1)
    (hd : ‖y-x‖^2 = r^2+s^2-2*r*s*g) :
    g < mean-2*(k-1/2)^2 ∧ g < mean := by
  have h := norm_add_le (y-x) x
  rw [sub_add_cancel] at h
  have hp : 2-k < ‖y-x‖ := by linarith
  have c := chord r s g ‖y-x‖ hs hsr hr hd (by linarith)
  have z : (2-k)^2 < ‖y-x‖^2 := by
    nlinarith [mul_pos (sub_pos.mpr hp) (show 0 < ‖y-x‖ + (2-k) by linarith)]
  constructor <;> nlinarith [sq_nonneg (k-1/2)]

theorem robust (e : ℝ) (h : e ≤ 28/1000) :
    (189/100)*(1+e) < 2-2*e := by linarith

assert_no_sorry near
assert_no_sorry project
assert_no_sorry chord
assert_no_sorry separate
assert_no_sorry robust
end Proofs.Bearings
