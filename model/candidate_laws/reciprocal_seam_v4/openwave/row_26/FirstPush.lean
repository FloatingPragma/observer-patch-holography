import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! First source-dependent outward displacement on a compensated path.
The path enumeration, alignment, and independent return experiment are
inputs. No hypothesis equates write counts or path indices with distance.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/FirstPush.lean -/

namespace ReciprocalSeam.FirstPush
noncomputable section
open Complex

def a : ℂ := ⟨1/2, -1/2⟩
def b : ℂ := ⟨1/2, 1/2⟩

/-- Subtract the right-bin probability with no source. The two final
spectator words in the occupied case are distinguished before summing. -/
theorem rightBin (U W : ℂ) :
    normSq (b*a*U + a*a*W) + normSq (a*b*W) - normSq (b*a*U + a*W) =
      -(star U * W).re / 2 := by
  simp [normSq_apply, a, b, mul_re, mul_im]
  ring

/-- X is the joint tip and facing weight, Y the signed cross term. -/
def shift (d : ℕ) (X Y : ℝ) : ℝ := (((d : ℝ)-1)*X - Y) / 4^d
def hit (d : ℕ) (X : ℝ) : ℝ := 4*X/8^d

/-- At separation n+1 the two fronts have n hops before encounter.
The W input includes n paths with two stays and one path from R. -/
theorem front (n : ℕ) (tip L R : ℂ) :
    let M := b^n * tip
    let U := b^n * L
    let W := b^n * (-(n : ℂ) * b * L + a*R)
    (-(star U * W).re / 2 * normSq M) =
      shift (n+1) (normSq tip * normSq L) (normSq tip * 2 * (a*star L*R).re) := by
  have core (z : ℂ) :
      (star (z*L) * (z * (-(n : ℂ) * b * L + a*R))).re =
        normSq z * (-(n : ℝ)*normSq L/2 + (a*star L*R).re) := by
    simp [normSq_apply, a, b, mul_re, mul_im]
    ring
  have power : normSq (b^n) = (1/2 : ℝ)^n := by
    rw [map_pow]
    congr 1
    norm_num [normSq_apply, b]
  dsimp only
  rw [core, map_mul, power]
  unfold shift
  rw [div_pow, one_pow, show (4 : ℝ) = 2^2 by norm_num, pow_succ, pow_right_comm (2 : ℝ) 2 n]
  push_cast
  field_simp
  ring

/-- Subtraction eliminates the phase-sensitive cross term. The gain
2^d/4 avoids truncated natural subtraction when d=1. -/
theorem pair (d : ℕ) (X Y : ℝ) :
    4 * shift (d+1) X Y - shift d X Y = X / 4^d ∧
    X / 4^d = 2^d / 4 * hit d X := by
  unfold shift hit
  rw [pow_succ, show (8 : ℝ) = 2*4 by norm_num, mul_pow]
  push_cast
  constructor <;> field_simp
  ring

/-- Each arm may have different tip and probe amplitudes. For this
comparison the ensemble and the facing convention are shared across d. -/
theorem mixture {ι : Type*} (s : Finset ι) (d : ℕ) (w X Y : ι → ℝ) :
    4 * (∑ i ∈ s, w i * shift (d+1) (X i) (Y i)) -
      (∑ i ∈ s, w i * shift d (X i) (Y i)) =
      2^d / 4 * (∑ i ∈ s, w i * hit d (X i)) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  obtain ⟨h, h'⟩ := pair d (X i) (Y i)
  rw [mul_left_comm 4, ← mul_sub, h, h']
  ring

theorem held (X Y : ℝ) :
    4 * shift 3 X Y - shift 2 X Y = hit 2 X ∧
    16 * shift 4 X Y = shift 2 X Y + 2 * hit 2 X := by
  norm_num [shift, hit]
  constructor <;> ring

/-- A common inward inverse square on independently calibrated positive
radii has the opposite sign if the second radius is at most twice the first. -/
theorem inward {K r s : ℝ} (hk : 0 < K) (hr : 0 < r) (hs : 0 < s) :
    let contrast := 4 * (-K/s^2) - (-K/r^2)
    (s ≤ 2*r → contrast ≤ 0) ∧ (s < 2*r → contrast < 0) := by
  have factor : 4 * (-K/s^2) - (-K/r^2) = K*(s+2*r)*(s-2*r)/(s^2*r^2) := by
    field_simp
    ring
  dsimp
  rw [factor]
  constructor
  · intro h
    exact div_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonneg_of_nonpos (by positivity) (sub_nonpos.mpr h)) (by positivity)
  · intro h
    exact div_neg_of_neg_of_pos
      (mul_neg_of_pos_of_neg (by positivity) (sub_neg.mpr h)) (by positivity)

assert_no_sorry rightBin
assert_no_sorry front
assert_no_sorry pair
assert_no_sorry mixture
assert_no_sorry held
assert_no_sorry inward

end
end ReciprocalSeam.FirstPush
