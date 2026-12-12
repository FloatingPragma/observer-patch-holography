import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace RimReference

/-- The alternating Taylor bounds on one half-gap suffice. -/
theorem sine_envelope {x y : ℝ} (hx : 0 ≤ x) (hx' : x ≤ 1)
    (a : x - x^3/6 ≤ y) (b : y ≤ x - x^3/6+x^5/120) :
    -(1/20 : ℝ) ≤ x - 8*y/7 ∧ x - 8*y/7 ≤ 1/20 := by
  have h : 0 ≤ (x-51/100)^2*(x+102/100) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have h₂ : 0 ≤ 1-x^2 := by nlinarith
  have h₃ : 0 ≤ x^3 := pow_nonneg hx 3
  constructor
  · nlinarith only [h,hx',b,mul_nonneg h₃ h₂]
  · nlinarith only [hx',a,mul_nonneg hx h₂]

/-- The sum of two-flank even and odd reports is two. The remaining
odd reports contribute one to the energy sum. -/
theorem imbalance {even odd b : ℝ} (reports : even+odd=2)
    (exchange : 52+b=50+1+odd) : even=1-b ∧ odd=1+b := by
  constructor <;> linarith

/-- A zero joint gradient along every accessible independent parity
variation conflicts with a strictly biased populated line, when all
other lines have the same sign. -/
theorem no_joint_reference {even odd b t₀ t₁ t₂ : ℝ}
    (reports : even+odd=2) (exchange : 52+b=50+1+odd)
    (stationary : even=odd)
    (energy : b = -(t₀+t₁+t₂))
    (a : 0 < t₀) (d : 0 ≤ t₁) (e : 0 ≤ t₂) : False := by
  linarith

/-- Signed contrast implies a gap even without line positivity. -/
theorem witness {r b r₀ : ℝ} (h : b + 8*r/7 ≤ 1/20)
    (observed : r₀ ≤ r) : 8*r₀/7-1/20 ≤ -b := by linarith

assert_no_sorry sine_envelope
assert_no_sorry imbalance
assert_no_sorry no_joint_reference
assert_no_sorry witness
end RimReference
