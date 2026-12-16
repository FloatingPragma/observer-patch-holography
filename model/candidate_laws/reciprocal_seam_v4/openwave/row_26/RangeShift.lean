import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional range check on two matched terminal laws.
The only frequency changes are +δ at 4 and −δ at 5. The squared ranges
34 and 45 are one in a common calibration, and 35 has square s.
The geometry and the dephased transition law are separate premises. -/

namespace ReciprocalSeam.RangeShift

variable {δ s d₃ d₄ : ℝ}

structure Shift (δ s d₃ d₄ : ℝ) : Prop where
  atThree : d₃ = δ * 1 + (-δ) * s
  atFour : d₄ = δ * 0 + (-δ) * 1

theorem changes (h : Shift δ s d₃ d₄) :
    d₃ = δ * (1-s) ∧ d₄ = -δ := by
  rw [h.atThree, h.atFour]
  constructor <;> ring

theorem recover (h : Shift δ s d₃ d₄) (nz : δ ≠ 0) :
    s = 1 + d₃ / d₄ := by
  rw [(changes h).1, (changes h).2]
  apply sub_eq_iff_eq_add'.mp
  apply (eq_div_iff (neg_ne_zero.mpr nz)).mpr
  ring

theorem layouts (h : Shift δ s d₃ d₄) (nz : δ ≠ 0) :
    (s = 3 → d₃ / d₄ = 2) ∧
    (s = 2 + 2 / Real.sqrt 5 → d₃ / d₄ = 1 + 2 / Real.sqrt 5) := by
  constructor <;> intro hs <;> linarith only [hs, recover h nz]

theorem separated : 1 + 2 / Real.sqrt 5 < (2 : ℝ) := by
  have h : 2 < Real.sqrt 5 := by
    nlinarith [Real.sqrt_nonneg 5, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5)]
  have pos : 0 < Real.sqrt 5 := by linarith
  linarith [(div_lt_one pos).mpr h]

/-- Absolute errors in the reported differences x and y. A resolved observed
denominator also certifies the true redistribution is nonzero. -/
theorem error (h : Shift δ s d₃ d₄) {x y ε₃ ε₄ : ℝ}
    (hx : |x-d₃| ≤ ε₃) (hy : |y-d₄| ≤ ε₄) (ok : ε₄ < |y|) :
    δ ≠ 0 ∧ |(1 + x/y) - s| ≤ (ε₃ + |s-1| * ε₄) / |y| := by
  have pos := lt_of_le_of_lt ((abs_nonneg _).trans hy) ok
  have ny := abs_pos.mp pos
  constructor
  · intro hz
    rw [(changes h).2, hz, neg_zero, sub_zero] at hy
    exact ok.not_ge hy
  apply (le_div_iff₀ pos).mpr
  rw [← abs_mul]
  have id : (1+x/y-s)*y = (x-d₃) - (s-1)*(y-d₄) := by
    rw [(changes h).1, (changes h).2, sub_mul, add_mul, div_mul_cancel₀ _ ny]
    ring
  rw [id]
  refine (abs_sub _ _).trans (add_le_add hx ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left hy (abs_nonneg _)

/-- With coherence removed, assume a common transfer probability p on 45.
A fixed p can hide cancelling input differences as well as equal inputs. -/
theorem dephased {p a b c d r t : ℝ}
    (hr : r = p*a + (1-p)*b) (ht : t = p*c + (1-p)*d) :
    (r = t ↔ p*(a-c) + (1-p)*(b-d) = 0) ∧ (a = c → b = d → r = t) := by
  rw [hr, ht]
  constructor
  · constructor <;> intro h <;> linarith
  · intro ha hb
    rw [ha, hb]

assert_no_sorry changes
assert_no_sorry recover
assert_no_sorry layouts
assert_no_sorry separated
assert_no_sorry error
assert_no_sorry dephased

/-- Same terminal visibility in both arms, both centre settings and the
idle sign. Any additive offsets cancel in the arm differences. The idle
sign is in unit sign normalization before angular differentiation. -/
structure Visible (δ s v₄ v₅ d₃ d₄ idle : ℝ) : Prop where
  three : d₃ = δ * v₄ - δ * v₅ * s
  four : d₄ = -δ * v₅
  reference : idle = δ * v₄ - δ * v₅

variable {v₄ v₅ idle : ℝ}

theorem visible_shift (h : Visible δ s v₄ v₅ d₃ d₄ idle) :
    Shift (δ * v₅) s (d₃ - idle) d₄ := by
  constructor
  · rw [h.three, h.reference]
    ring
  · rw [h.four]
    ring

theorem visible_recover (h : Visible δ s v₄ v₅ d₃ d₄ idle)
    (nz : δ ≠ 0) (det : v₅ ≠ 0) :
    s = 1 + (d₃ - idle) / d₄ :=
  recover (visible_shift h) (mul_ne_zero nz det)

theorem visible_naive (h : Visible δ s v₄ v₅ d₃ d₄ idle)
    (nz : δ ≠ 0) (det : v₅ ≠ 0) :
    1 + d₃ / d₄ = 1 + s - v₄ / v₅ := by
  rw [h.three, h.four, add_sub_assoc]
  congr 1
  apply (div_eq_iff (mul_ne_zero (neg_ne_zero.mpr nz) det)).mpr
  have cancel : v₄ / v₅ * (-δ * v₅) = -δ * v₄ := by
    rw [mul_left_comm, div_mul_cancel₀ _ det]
  rw [sub_mul, cancel]
  ring

/-- A genuine loss at 4 alone makes the uncorrected colour answer equal
to the planar prediction. The idle contrast removes this false positive. -/
theorem false_three (nz : δ ≠ 0)
    (h : Visible δ (2 + 2 / Real.sqrt 5) (2 / Real.sqrt 5) 1 d₃ d₄ idle) :
    0 < 2 / Real.sqrt 5 ∧ 2 / Real.sqrt 5 < 1 ∧
    1 + d₃ / d₄ = 3 ∧ 1 + (d₃ - idle) / d₄ < 3 := by
  have naive := visible_naive h nz one_ne_zero
  rw [div_one] at naive
  refine ⟨div_pos (by norm_num) (Real.sqrt_pos.2 (by norm_num)), ?_, ?_, ?_⟩
  · linarith only [separated]
  · linarith only [naive]
  · linarith only [visible_recover h nz one_ne_zero, separated]

theorem visible_error (h : Visible δ s v₄ v₅ d₃ d₄ idle)
    {x y i ε₃ ε₄ ε₀ : ℝ}
    (hx : |x-d₃| ≤ ε₃) (hy : |y-d₄| ≤ ε₄) (hi : |i-idle| ≤ ε₀)
    (ok : ε₄ < |y|) :
    δ * v₅ ≠ 0 ∧
      |(1 + (x-i)/y) - s| ≤ (ε₃ + ε₀ + |s-1| * ε₄) / |y| := by
  have corrected : |x-i-(d₃-idle)| ≤ ε₃ + ε₀ := by
    rw [show x-i-(d₃-idle) = (x-d₃)-(i-idle) by ring]
    exact (abs_sub _ _).trans (add_le_add hx hi)
  exact error (visible_shift h) corrected hy ok

assert_no_sorry visible_shift
assert_no_sorry visible_recover
assert_no_sorry visible_naive
assert_no_sorry false_three
assert_no_sorry visible_error

end ReciprocalSeam.RangeShift
