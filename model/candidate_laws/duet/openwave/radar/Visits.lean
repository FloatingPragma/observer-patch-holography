import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Reconstructing a resistance between two targets from one observer

Use X and Y for the resistances from home a to j and k separately.
D is the resistance from j to k. R is the resistance from a to the two
targets wired together. Sending unit current with fraction t to j and
the remainder to k is assumed to have optimized energy `energy X Y D t`.
At the equipotential split s the two target potentials coincide.

The lemmas prove the scalar inversion. Identifying the measured visits
with unit-voltage hitting probabilities, establishing the energy model
on the same network and controlling sampling errors are separate steps.
-/

namespace OPH.Duet.Visits

noncomputable section

/-- With unit voltage difference and three unit outgoing conductances,
the voltage drops are v₁,v₂,v₃. For the hit reading, the first step is
uniform and the three conditional chances equal the corresponding drops.
The target may be a single home or the union of two homes. -/
theorem hit {v₁ v₂ v₃ R c : ℝ} (current : R * (v₁ + v₂ + v₃) = 1)
    (first : c = (v₁ + v₂ + v₃) / 3) : c = 1 / (3 * R) := by
  have hR : R ≠ 0 := by
    intro h
    rw [h, zero_mul] at current
    exact zero_ne_one current
  apply (eq_div_iff (mul_ne_zero (by norm_num : (3 : ℝ) ≠ 0) hR)).2
  rw [first, ← current]
  ring

/-- Split energy in terms of three pairwise resistances. -/
def energy (X Y D t : ℝ) : ℝ :=
  t * X + (1 - t) * Y - t * (1 - t) * D

variable {X Y D s R : ℝ}

/-- Two triangle inequalities suffice to place the equipotential split
in the closed interval. This includes either zero-current branch. -/
theorem split_exists (pos : 0 < D) (left : X ≤ Y + D) (right : Y ≤ X + D) :
    ∃ t : ℝ, 0 ≤ t ∧ t ≤ 1 ∧ X - Y = (1 - 2 * t) * D := by
  have hd : 0 < 2 * D := by linarith
  let t := (D - X + Y) / (2 * D)
  have h : t * (2 * D) = D - X + Y := div_mul_cancel₀ _ hd.ne'
  refine ⟨t, div_nonneg (by linarith) hd.le, (div_le_iff₀ hd).2 (by linarith), ?_⟩
  linarith only [h]

theorem energy_gap (equip : X - Y = (1 - 2 * s) * D) (t : ℝ) :
    energy X Y D t - energy X Y D s = (t - s)^2 * D := by
  calc
    _ = (t - s)^2 * D + (t - s) * ((X - Y) - (1 - 2 * s) * D) := by
      unfold energy
      ring
    _ = _ := by rw [equip, sub_self, mul_zero, add_zero]

/-- The equipotential split minimizes energy even among real signed splits. -/
theorem minimal (pos : 0 < D) (equip : X - Y = (1 - 2 * s) * D) (t : ℝ) :
    energy X Y D s ≤ energy X Y D t := by
  rw [← sub_nonneg, energy_gap equip]
  exact mul_nonneg (sq_nonneg _) pos.le

theorem strict_minimal (pos : 0 < D) (equip : X - Y = (1 - 2 * s) * D)
    {t : ℝ} (ne : t ≠ s) : energy X Y D s < energy X Y D t := by
  rw [← sub_pos, energy_gap equip]
  exact mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr ne)) pos

/-- Read the two decreases in resistance by testing t = 1 and t = 0. -/
theorem drops (equip : X - Y = (1 - 2 * s) * D) (wired : R = energy X Y D s) :
    X - R = (1 - s)^2 * D ∧ Y - R = s^2 * D := by
  rw [wired]
  exact ⟨by simpa [energy] using energy_gap equip 1,
    by simpa [energy] using energy_gap equip 0⟩

/-- Positive square roots recover the nonnegative current fractions.
No division by s or 1-s occurs. -/
theorem reconstruct (pos : 0 < D) (lo : 0 ≤ s) (hi : s ≤ 1)
    (equip : X - Y = (1 - 2 * s) * D) (wired : R = energy X Y D s) :
    (Real.sqrt (X - R) + Real.sqrt (Y - R))^2 = D := by
  obtain ⟨hx, hy⟩ := drops equip wired
  rw [hx, hy, Real.sqrt_mul (sq_nonneg _), Real.sqrt_mul (sq_nonneg _),
    Real.sqrt_sq (sub_nonneg.mpr hi), Real.sqrt_sq lo, ← add_mul, sub_add_cancel,
    one_mul, Real.sq_sqrt pos.le]

/-- A form needing only the triangle inequalities and the assertion
that the wired resistance is the attained minimum over feasible splits. -/
theorem from_minimum (pos : 0 < D) (left : X ≤ Y + D) (right : Y ≤ X + D)
    (lower : ∀ t : ℝ, 0 ≤ t → t ≤ 1 → R ≤ energy X Y D t)
    (attained : ∃ t : ℝ, 0 ≤ t ∧ t ≤ 1 ∧ R = energy X Y D t) :
    (Real.sqrt (X - R) + Real.sqrt (Y - R))^2 = D := by
  obtain ⟨u, lo, hi, equip⟩ := split_exists pos left right
  obtain ⟨t, _, _, ht⟩ := attained
  apply reconstruct pos lo hi equip
  exact le_antisymm (lower u lo hi) ((minimal pos equip t).trans_eq ht.symm)

assert_no_sorry hit
assert_no_sorry split_exists
assert_no_sorry energy_gap
assert_no_sorry minimal
assert_no_sorry strict_minimal
assert_no_sorry drops
assert_no_sorry reconstruct
assert_no_sorry from_minimum

end
end OPH.Duet.Visits
