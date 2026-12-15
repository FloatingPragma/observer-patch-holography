import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The rational bounds on the folded projections are inputs.
From the RER Lean directory use lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/CentredProfile.lean -/

namespace ReciprocalSeam.CentredProfile

/-- The two sloping sides give a single looser absolute-value bound. -/
private theorem sloping {u h t : ℝ} (t0 : 0 ≤ t) (t1 : t ≤ 1)
    (hu : |u| ≤ t/2) (hn : h ≤ 0)
    (first : -h ≤ 56/100*t - u/2)
    (second : u ≤ 0 → -h ≤ 68/100*t + u/2) :
    u^2 + h^2 - h/3 ≤ 29/40*t := by
  have f : -h + |u|/2 ≤ 68/100*t := by
    rcases le_total 0 u with e | e
    · rw [abs_of_nonneg e]
      linarith
    rw [abs_of_nonpos e]
    linarith only [second e]
  have g : -h ≤ 68/100*t := by linarith [abs_nonneg u]
  have a := mul_le_mul_of_nonneg_right hu (abs_nonneg u)
  rw [← sq, sq_abs] at a
  have b := mul_le_mul_of_nonneg_left f t0
  have c := mul_le_mul_of_nonneg_left g (neg_nonneg.mpr hn)
  have d := mul_le_mul_of_nonneg_left g (show 0 ≤ 1/3 - 32/100*t by linarith)
  linarith only [a, b, c, d, t0, mul_le_mul_of_nonneg_left t1 t0]

/-- The coefficient 11/40 gives a little slack over the one-quarter estimate. -/
theorem profile {u h z t : ℝ} (shape : u^2 + h^2 + z^2 = t) (t1 : t ≤ 1)
    (hu : |u| ≤ t/2) (hh : -h ≤ 81/100*t)
    (first : 1/2 ≤ t → -h ≤ 56/100*t - u/2)
    (second : 1/2 ≤ t → u ≤ 0 → -h ≤ 68/100*t + u/2) :
    11/40*t ≤ z^2 + h/3 ∧ t ≤ 4*z^2 + 4*h/3 := by
  have t0 : 0 ≤ t := by linarith [abs_nonneg u]
  have p := pow_le_pow_left₀ (abs_nonneg u) hu 2
  rw [sq_abs] at p
  have bound : 11/40*t ≤ z^2 + h/3 := by
    rcases le_total h 0 with hn | hp
    · rcases le_total t (1/2) with small | large
      · have q := pow_le_pow_left₀ (neg_nonneg.mpr hn) hh 2
        linarith only [shape, p, q, hh, t0, mul_le_mul_of_nonneg_left small t0]
      linarith only [shape, sloping t0 t1 hu hn (first large) (second large)]
    rcases le_total (33/40*t) h with big | small
    · linarith only [big, sq_nonneg z]
    have q := mul_le_mul_of_nonneg_left (show h ≤ 33/40 by linarith) hp
    linarith only [shape, p, q, small, t0, mul_le_mul_of_nonneg_left t1 t0]
  exact ⟨bound, by linarith only [bound, t0]⟩

/-- Centre the offsets in both transverse directions. Any common finite
distribution in the given height range then has this second-moment bound. -/
theorem centred {n : ℕ} {p t h z : Fin n → ℝ} {L U : ℝ}
    (hp : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
    (mh : ∑ i, p i * h i = 0) (mz : ∑ i, p i * z i = 0)
    (height : ∀ i, L ≤ z i ∧ z i ≤ U)
    (local_bound : ∀ i, 11/40*t i ≤ (z i)^2 + h i/3) :
    11/40 * ∑ i, p i * t i ≤ -L*U := by
  have comp : ∑ i, 11/40 * (p i * t i) ≤
      ∑ i, ((U+L) * (p i * z i) - (L*U) * p i + (1/3) * (p i * h i)) := by
    apply Finset.sum_le_sum
    intro i _
    have a := mul_nonneg (sub_nonneg.mpr (height i).1) (sub_nonneg.mpr (height i).2)
    have b := mul_le_mul_of_nonneg_left (local_bound i) (hp i)
    linarith only [b, mul_nonneg (hp i) a]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, total, mz, mh] at comp
  simpa using comp

assert_no_sorry profile
assert_no_sorry centred

end ReciprocalSeam.CentredProfile
