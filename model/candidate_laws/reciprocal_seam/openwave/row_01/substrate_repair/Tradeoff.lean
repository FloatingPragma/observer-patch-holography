import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.SubstrateRepair

-- Split complex amplitudes into real coordinates in the span of the three
-- residual vectors, including the environment and any unread link.
variable {ι : Type*} [Fintype ι]

noncomputable def mass (v : ι → ℝ) : ℝ := ∑ i, v i ^ 2

/-- Projection back on an equal-weight column. Each argument is the
residual vector after its conditional link shift has been undone. -/
noncomputable def hit (a b : ι → ℝ) : ℝ := (∑ i, (a i + b i) ^ 2) / 4

/-- The same interaction on unchanged flux z and two transfers x,y.
The vectors can be contractions if success also checks the opening field. -/
theorem tradeoff {z x y : ι → ℝ} (hz : mass z ≤ 1) (hx : mass x ≤ 1) (hy : mass y ≤ 1)
    (h : 1 ≤ hit z x + hit z y) :
    (hit z x + hit z y - 1) ^ 2 ≤ hit x y := by
  let k := hit z x + hit z y - 1
  have hp : 0 ≤ k := sub_nonneg.mpr h
  have aux (i : ι) :
      2*k*((z i + x i)^2 + (z i + y i)^2) ≤
      (x i + y i)^2 + (4*k^2 + 4*k)*z i^2 + 2*k*x i^2 + 2*k*y i^2 := by
    nlinarith [sq_nonneg (x i + y i - 2*k*z i)]
  have ht := Finset.sum_le_sum (s := Finset.univ) (fun i _ => aux i)
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum] at ht
  have hu : 2*k*(hit z x + hit z y) ≤ hit x y + k^2 + 2*k := by
    have hm : 0 ≤ 4*k^2 + 4*k := by nlinarith [sq_nonneg k]
    have hn : 0 ≤ 2*k := by linarith
    unfold mass at hz hx hy
    unfold hit
    linarith [mul_le_mul_of_nonneg_left hz hm, mul_le_mul_of_nonneg_left hx hn,
      mul_le_mul_of_nonneg_left hy hn]
  dsimp [k] at hu
  nlinarith

theorem perfect {z x y : ι → ℝ} (hz : mass z ≤ 1) (hx : mass x ≤ 1) (hy : mass y ≤ 1)
    (ha : hit z x = 1) (hb : hit z y = 1) : hit x y = 1 := by
  have lo := tradeoff hz hx hy (by linarith)
  rw [ha, hb] at lo
  have aux (i : ι) : (x i + y i)^2 ≤ 2*x i^2 + 2*y i^2 := by
    nlinarith [sq_nonneg (x i - y i)]
  have hi := Finset.sum_le_sum (s := Finset.univ) (fun i _ => aux i)
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum] at hi
  unfold mass at hx hy
  unfold hit at lo ⊢
  linarith

theorem full_drop {z x y : ι → ℝ} (hz : mass z ≤ 1) (hx : mass x ≤ 1) (hy : mass y ≤ 1)
    (h : hit x y = 0) : hit z x ≤ 1/2 ∨ hit z y ≤ 1/2 := by
  by_cases ha : hit z x ≤ 1/2
  · exact Or.inl ha
  by_cases hb : hit z y ≤ 1/2
  · exact Or.inr hb
  have hp : 0 < hit z x + hit z y - 1 := by linarith
  have ht := tradeoff hz hx hy (by linarith)
  linarith [mul_pos hp hp]

-- If one shift vanishes, the other quiet probe is exactly the strict one.
theorem silent {z x y : ι → ℝ} (h : x = z ∨ y = z) :
    hit x y = hit z y ∨ hit x y = hit z x := by
  rcases h with rfl | rfl
  · exact Or.inl rfl
  · exact Or.inr (by unfold hit; simp only [add_comm (x _) (y _)])

assert_no_sorry tradeoff
assert_no_sorry perfect
assert_no_sorry full_drop
assert_no_sorry silent

end ReciprocalSeam.SubstrateRepair
