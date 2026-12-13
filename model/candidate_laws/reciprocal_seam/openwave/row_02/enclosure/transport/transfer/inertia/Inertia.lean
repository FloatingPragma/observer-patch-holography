import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A conditional three-line test. The common conversion from inverse
curvature to energy is a physical hypothesis. Only lines 0 and 1 enter
the inferred intercept. Line 2 tests the same conversion independently. -/

namespace ReciprocalSeam.Row02.Inertia

variable {R k d₁ d₂ c₀ c₁ c₂ : ℝ}

/-- Subtract two lines after clearing the two curvature denominators. -/
theorem difference (hc₀ : 0 < c₀) (hc₁ : 0 < c₁)
    (h₀ : 1 / c₀ = k * R) (h₁ : 1 / c₁ = k * (R + d₁)) :
    R * (c₀ - c₁) = d₁ * c₁ := by
  have a := (div_eq_iff hc₀.ne').mp h₀
  have b := (div_eq_iff hc₁.ne').mp h₁
  have hk : k ≠ 0 := by
    intro hz
    simp [hz] at a
  apply mul_left_cancel₀ hk
  linarith only [a, b]

/-- A positive first gap guarantees a nonzero curvature difference. -/
theorem recover (hc₀ : 0 < c₀) (hc₁ : 0 < c₁) (hd₁ : 0 < d₁)
    (h₀ : 1 / c₀ = k * R) (h₁ : 1 / c₁ = k * (R + d₁)) :
    R = d₁ * c₁ / (c₀ - c₁) := by
  have h := difference hc₀ hc₁ h₀ h₁
  have hne : c₀ - c₁ ≠ 0 := by
    intro hz
    rw [hz, mul_zero] at h
    exact (mul_pos hd₁ hc₁).ne h
  exact (eq_div_iff hne).mpr h

/-- Cross-multiplication gives a test with no fitted scale or intercept. -/
theorem consistency (hc₀ : 0 < c₀) (hc₁ : 0 < c₁) (hc₂ : 0 < c₂)
    (h₀ : 1 / c₀ = k * R) (h₁ : 1 / c₁ = k * (R + d₁))
    (h₂ : 1 / c₂ = k * (R + d₂)) :
    d₁ * (c₀ - c₂) * c₁ = d₂ * (c₀ - c₁) * c₂ := by
  calc
    _ = (d₁ * c₁) * (c₀ - c₂) := by ring
    _ = (d₂ * c₂) * (c₀ - c₁) := by
      rw [← difference hc₀ hc₁ h₀ h₁, ← difference hc₀ hc₂ h₀ h₂]
      ring
    _ = _ := by ring

/-- The third curvature is fixed by the first two and the measured gaps. -/
theorem predict (hc₀ : 0 < c₀) (hc₁ : 0 < c₁) (hc₂ : 0 < c₂) (hd₁ : 0 < d₁)
    (h₀ : 1 / c₀ = k * R) (h₁ : 1 / c₁ = k * (R + d₁))
    (h₂ : 1 / c₂ = k * (R + d₂)) :
    c₂ = d₁ * c₀ * c₁ / (d₁ * c₁ + d₂ * (c₀ - c₁)) := by
  have h : c₂ * (d₁ * c₁ + d₂ * (c₀ - c₁)) = d₁ * c₀ * c₁ := by
    linarith only [consistency hc₀ hc₁ hc₂ h₀ h₁ h₂]
  have hne : d₁ * c₁ + d₂ * (c₀ - c₁) ≠ 0 := by
    intro hz
    rw [hz, mul_zero] at h
    exact (mul_pos (mul_pos hd₁ hc₀) hc₁).ne h
  exact (eq_div_iff hne).mpr h

/-- Once the first two lines are calibrated, a zero inverse-curvature
residual is equivalent to the held line obeying that same relation. -/
theorem inverse_test (hd₁ : 0 < d₁)
    (h₀ : 1 / c₀ = k * R) (h₁ : 1 / c₁ = k * (R + d₁)) :
    d₁ * (1 / c₂ - 1 / c₀) = d₂ * (1 / c₁ - 1 / c₀) ↔
      1 / c₂ = k * (R + d₂) := by
  rw [h₀, h₁]
  constructor
  · intro h
    apply mul_left_cancel₀ hd₁.ne'
    linarith only [h]
  · intro h
    rw [h]
    ring


/-- If all three contributions have nonpositive second differences, no
nonnegative reweighting with a constant offset produces a positive one. -/
theorem sign_test (a b c x y z u v w l m n t : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h₀ : z-2*y+x ≤ 0) (h₁ : w-2*v+u ≤ 0) (h₂ : n-2*m+l ≤ 0) :
    (t+a*z+b*w+c*n)-2*(t+a*y+b*v+c*m)+(t+a*x+b*u+c*l) ≤ 0 := by
  linarith only [mul_nonneg ha (neg_nonneg.mpr h₀),
    mul_nonneg hb (neg_nonneg.mpr h₁), mul_nonneg hc (neg_nonneg.mpr h₂)]

end ReciprocalSeam.Row02.Inertia
