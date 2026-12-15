import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Overlapping unit balls, with a common translated positive profile supported
in the unit ball. The geometric interpretation and angular sampling rule are
hypotheses. Check from the RER Lean directory with lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RegionalOverlap.lean -/

namespace ReciprocalSeam.RegionalOverlap

/-- The inner and outer readings alone enforce the error floor.
Here t is the mean squared radius and w the mean per neighbouring ball. -/
theorem discrepancy {k t w e : ℝ} (hk : 0 ≤ k) (hl : k ≤ 1/3)
    (hw : k*t ≤ w) (inner : 2/5 - e ≤ 1 - t + w)
    (outer : 1 - t + 3*w ≤ 2/5 + e) :
    k*(3/5) ≤ (1-2*k)*e := by
  have h : w ≤ e := by linarith
  have u := mul_le_mul_of_nonneg_left h (show 0 ≤ 1 - 3*k by linarith)
  linarith only [u, hw, mul_le_mul_of_nonneg_left outer hk]

/-- At fixed radius, the supplied uniform angular average is r/2 (1-r/2)^2. -/
theorem radial {r : ℝ} (h : 0 ≤ r) (hr : r ≤ 1) :
    (1/8)*r^2 ≤ r/2*(1-r/2)^2 := by
  have a := mul_nonneg h (sub_nonneg.mpr hr)
  linarith only [mul_nonneg a (show 0 ≤ 4-r by linarith)]

theorem radial_error {t w e : ℝ} (hw : (1/8)*t ≤ w)
    (inner : 2/5 - e ≤ 1 - t + w) (outer : 1 - t + 3*w ≤ 2/5 + e) :
    1/10 ≤ e := by
  linarith only [discrepancy (by norm_num) (by norm_num) hw inner outer]

/-- At squared radius t and axial coordinate x, add both adjacent kernels. -/
noncomputable def off (t x : ℝ) := max (2*x - t) 0 + max (-2*x - t) 0

private theorem axis {t x : ℝ} :
    0 ≤ off t x ∧ 4*x^2 ≤ (t + off t x)^2 := by
  have a := le_max_right (2*x-t) 0
  have b := le_max_right (-2*x-t) 0
  refine ⟨add_nonneg a b, ?_⟩
  have h : |2*x| ≤ t + off t x := by
    unfold off
    apply abs_le.mpr
    constructor
    · linarith only [le_max_left (-2*x-t) 0, a]
    · linarith only [le_max_left (2*x-t) 0, b]
  have g := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at g
  linarith only [g]

noncomputable def k₃ := (Real.sqrt 2 - 1) / 6

/-- Three orthogonal axes, no assumption on directions of the profile. -/
theorem three_axes {t x y z : ℝ} (he : t = x^2 + y^2 + z^2) (ht : t ≤ 1) :
    k₃*t ≤ (off t x + off t y + off t z)/6 := by
  obtain ⟨a, ha⟩ := axis (t := t) (x := x)
  obtain ⟨b, hb⟩ := axis (t := t) (x := y)
  obtain ⟨c, hc⟩ := axis (t := t) (x := z)
  have h0 : 0 ≤ t := by linarith [sq_nonneg x, sq_nonneg y, sq_nonneg z]
  let s := off t x + off t y + off t z
  have h : 4*t ≤ 3*t^2 + 2*t*s + s^2 := by
    unfold s
    linarith only [he, ha, hb, hc, mul_nonneg a b, mul_nonneg a c, mul_nonneg b c]
  have g : (Real.sqrt 2*t)^2 ≤ (t+s)^2 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
    linarith only [h, mul_le_mul_of_nonneg_left ht h0]
  have hs : 0 ≤ t+s := add_nonneg h0 (add_nonneg (add_nonneg a b) c)
  have v : Real.sqrt 2*t ≤ t+s := by
    by_contra! bad
    linarith only [g, mul_pos (sub_pos.mpr bad) (add_pos_of_pos_of_nonneg (hs.trans_lt bad) hs)]
  unfold k₃
  unfold s at v
  linarith only [v]

theorem three_axes_error {t w e : ℝ} (hw : k₃*t ≤ w)
    (inner : 2/5 - e ≤ 1 - t + w) (outer : 1 - t + 3*w ≤ 2/5 + e) :
    k₃*(3/5) ≤ (1-2*k₃)*e := by
  have h := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have z := Real.sqrt_nonneg 2
  apply discrepancy _ _ hw inner outer
  · unfold k₃
    nlinarith
  · unfold k₃
    nlinarith

/-- A finite nonnegative mixture preserves the pointwise bound. -/
theorem mixture {n : ℕ} {p t w : Fin n → ℝ} {k : ℝ}
    (hp : ∀ i, 0 ≤ p i) (hw : ∀ i, k * t i ≤ w i) :
    k * (∑ i, p i * t i) ≤ ∑ i, p i * w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (hw i) (hp i)

assert_no_sorry radial
assert_no_sorry radial_error
assert_no_sorry three_axes
assert_no_sorry three_axes_error
assert_no_sorry mixture

end ReciprocalSeam.RegionalOverlap
