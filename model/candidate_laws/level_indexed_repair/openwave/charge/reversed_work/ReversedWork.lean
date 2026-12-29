import Mathlib.Tactic

namespace ReversedWork

/-- Equal terminal stock, paired internal payments and no lost work in each
    arm suffice. Opening and terminal stocks can vary between directions. -/
theorem matchedSavings (sR sL nR nL g bR cR bL cL : ℤ)
    (r0 : sR + bR = nR) (r1 : sR + g + cR = nR)
    (l0 : sL + bL = nL) (l1 : sL + g + cL = nL) :
    bR - cR = g ∧ bL - cL = g ∧ (bR - cR) - (bL - cL) = 0 := by
  omega

/-- Two exact integer work readings on an electron standard can fix every
    real charge that independently couples in the same ratio at both settings. -/
theorem primitiveStandard (q : ℝ) (m n a b u v : ℤ)
    (primitive : u*m + v*n = 1)
    (first : (a : ℝ) = q * m) (second : (b : ℝ) = q * n) :
    q = ((u*a + v*b : ℤ) : ℝ) := by
  have h : (u : ℝ) * m + (v : ℝ) * n = 1 := by exact_mod_cast primitive
  push_cast
  rw [first, second]
  calc
    q = q * ((u : ℝ) * m + (v : ℝ) * n) := by rw [h, mul_one]
    _ = _ := by ring

/-- At reference gains two and three the recovered integer is second minus
    first. Independent bounds on both couplings add in this comparison. -/
theorem twoThreeErrors (q a b e₂ e₃ : ℝ)
    (h₂ : |a - 2*q| ≤ e₂) (h₃ : |b - 3*q| ≤ e₃) :
    |q - (b-a)| ≤ e₂ + e₃ := by
  rw [abs_le] at *
  constructor <;> linarith [h₂.1, h₂.2, h₃.1, h₃.2]

end ReversedWork
