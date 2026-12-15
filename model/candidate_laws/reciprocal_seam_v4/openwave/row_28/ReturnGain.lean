import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional 02-odd readings on a monitored first return.
The history axes are inputs from test_return_axes.py. Here a = √3 rX,
b = √3 rY, c = rZ, and m is the total two-mode weight. -/

namespace ReciprocalSeam.ReturnGain

noncomputable section

/-- Twice the conditional odd probability. -/
def read (m a b c i j k : ℝ) : ℝ := m + (i*a + j*b + k*c)/64

theorem calibrate {p joint d : ℝ} (pos : 0 < p)
    (model : joint = p * (d/2)) : 2 * joint / p = d := by
  rw [model]
  field_simp

/-- Through sweep two, changing the weight can leave both available
readings unchanged. Both examples have Bloch length below their weight. -/
theorem two_sweeps :
    read (1/2) 0 0 0 0 0 64 = read (3/4) (3/8) 0 (-1/4) 0 0 64 ∧
    read (1/2) 0 0 0 (-32) (-16) 16 = read (3/4) (3/8) 0 (-1/4) (-32) (-16) 16 ∧
    (3/8 : ℝ)^2/3 + (-1/4)^2 < (3/4)^2 := by
  norm_num [read]

/-- Four readings through sweep three suffice if subtraction is allowed. -/
theorem early (m a b c : ℝ) :
    let u := read m a b c 0 0 64
    let v := read m a b c (-32) (-16) 16
    let w := read m a b c 0 (-32) (-32)
    let t := read m a b c (-16) 32 16
    (2*u - 2*v + 5*w + 4*t)/9 = m ∧
    u - 2*v + w = a ∧
    (-u - 2*v - w + 4*t)/3 = b ∧
    (7*u + 2*v - 5*w - 4*t)/9 = c := by
  dsimp [read]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- The mean physical axis is (√3 x, √3 y, z). For the five axes
through sweep three the separating functional equals 1, 11/2, 1, 1, 17/8.
Only the second and fifth weights need be nonnegative for this bound. -/
theorem early_floor {p q r s t x y z : ℝ}
    (norm : p + q + r + s + t = 1) (hq : 0 ≤ q) (ht : 0 ≤ t)
    (hx : 64*x = -32*q - 16*s - 24*t)
    (hy : 64*y = -16*q - 32*r + 32*s + 12*t)
    (hz : 64*z = 64*p + 16*q - 32*r + 16*s - 44*t) :
    1 ≤ -9*x - 3*y + z ∧ 1/31 ≤ 3*x^2 + 3*y^2 + z^2 := by
  have h : 1 ≤ -9*x - 3*y + z := by linarith
  have h2 := mul_self_le_mul_self (by norm_num : (0 : ℝ) ≤ 1) h
  refine ⟨h, ?_⟩
  linarith only [h2, sq_nonneg (y+z), sq_nonneg (x+3*z), sq_nonneg (3*x-9*y)]

/-- Weights (5,0,14,12,0)/31 attain the lower bound. -/
theorem sharp_floor :
    let x : ℝ := -16*12/(64*31)
    let y : ℝ := (-32*14 + 32*12)/(64*31)
    let z : ℝ := (64*5 - 32*14 + 16*12)/(64*31)
    (5 + 14 + 12 : ℝ)/31 = 1 ∧ 3*x^2 + 3*y^2 + z^2 = 1/31 := by
  norm_num

/-- One additional sweep admits a convex reconstruction of m. -/
theorem late (m a b c : ℝ) :
    let u := read m a b c 0 0 64
    let v := read m a b c 0 (-32) (-32)
    let w := read m a b c (-16) 32 16
    let t := read m a b c 12 24 (-44)
    (5*u + 6*v + 3*w + 4*t)/18 = m ∧
    (3*u - 2*v - 5*w + 4*t)/2 = a ∧
    (-u - 6*v + 3*w + 4*t)/6 = b ∧
    (13*u - 6*v - 3*w - 4*t)/18 = c := by
  dsimp [read]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

assert_no_sorry calibrate
assert_no_sorry two_sweeps
assert_no_sorry early
assert_no_sorry early_floor
assert_no_sorry sharp_floor
assert_no_sorry late

end
end ReciprocalSeam.ReturnGain
