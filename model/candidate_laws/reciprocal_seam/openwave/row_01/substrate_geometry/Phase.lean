import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.SubstrateGeometry

open Real

private def a : ℕ → ℤ
  | 0 => 2
  | 1 => 8
  | n+2 => 8 * a (n+1) - 25 * a n

private theorem residue (n : ℕ) : a (n+1) % 5 ≠ 0 := by
  induction n with
  | zero => decide
  | succ n ih => rw [a]; omega

variable {t : ℝ}

private theorem recurrence (ht : cos t = 4/5) (n : ℕ) :
    (a n : ℝ) = 2 * 5^n * cos (n*t) := by
  induction n using Nat.twoStepInduction with
  | zero => simp [a]
  | one => norm_num [a, ht]
  | more n ih ih' =>
    have step := cos_add_cos ((n+2)*t) (n*t)
    rw [show ((n+2)*t + n*t)/2 = (n+1)*t by ring,
        show ((n+2)*t - n*t)/2 = t by ring, ht] at step
    rw [a, Int.cast_sub, Int.cast_mul, Int.cast_mul, ih', ih]
    push_cast
    rw [show cos ((n+2)*t) = 2 * cos ((n+1)*t) * (4/5) - cos (n*t) by linarith]
    ring

private theorem no_return (ht : cos t = 4/5) (n : ℕ) :
    cos (((n+1 : ℕ) : ℝ) * t) ≠ 1 := by
  intro h
  have he := recurrence ht (n+1)
  rw [h, mul_one] at he
  have hz : a (n+1) = 2 * 5^(n+1) := by exact_mod_cast he
  apply residue n
  rw [hz, pow_succ]
  omega

/-- A determinant power of the synthesized pulse can return only at power zero. -/
theorem infinite_order (ht : cos t = 4/5) (k : ℤ) (hk : cos (k*t) = 1) : k = 0 := by
  cases k with
  | ofNat n =>
    cases n with
    | zero => rfl
    | succ n => exact False.elim (no_return ht n (by simpa using hk))
  | negSucc n =>
    have he : Int.negSucc n = -((n+1 : ℕ) : ℤ) := by omega
    rw [he, Int.cast_neg, Int.cast_natCast, neg_mul, cos_neg] at hk
    exact False.elim (no_return ht n hk)

/-- x is the real discrepancy between a delivered share and a material
reference. Two perfect returns on the same share leave no phase alias. -/
theorem exact_share (ht : cos t = 4/5) (x : ℝ) (half : cos (π*x) = 1)
    (four : cos (4*t*x) = 1) : x = 0 := by
  obtain ⟨n, hn⟩ := (cos_eq_one_iff _).mp half
  have hx : x = 2*n := by apply mul_left_cancel₀ pi_pos.ne'; linarith
  have hz : 8*n = 0 := by
    apply infinite_order ht
    rw [hx] at four
    push_cast
    convert four using 2
    ring
  have : n = 0 := by omega
  simp [hx, this]

assert_no_sorry infinite_order
assert_no_sorry exact_share

end ReciprocalSeam.SubstrateGeometry
