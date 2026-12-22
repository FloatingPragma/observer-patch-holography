import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.RemovalEcho

/-- Removal from load 11 to load 01, compared with removal from 10 to 00,
is the connected work. The same identity holds in the other removal order. -/
theorem removal_difference (w00 w10 w01 w11 : ℝ) :
    (w11 - w01) - (w10 - w00) =
      (w11 - w10) - (w01 - w00) := by ring

/-- An exact midpoint interchange gives both paths the same product of
half-dwell phases, including any load-dependent source phase. The phase
of the interchange itself must agree on the two paths. -/
theorem midpoint_independent (marked clear interchange : ℂ) :
    marked * interchange * clear = clear * interchange * marked := by ring

/-- Suppose the free and echoed read share their terminal phase at each
load and time. Their difference measures the change of the removal gap
between the two load contexts. -/
theorem remove_timing (u v t phase₀ phase₁ : ℝ) :
    ((u * t + phase₁) - (v * t + phase₀)) - (phase₁ - phase₀) =
      (u - v) * t := by ring

/-- A residual mismatch in the echo phases has a direct uncertainty cost.
Here all phases refer to the same zero-referenced, unwrapped clock chart. -/
theorem mismatch_bound (u v t phase₀ phase₁ echo₀ echo₁ ε : ℝ)
    (h₀ : |phase₀ - echo₀| ≤ ε) (h₁ : |phase₁ - echo₁| ≤ ε) :
    |(((u * t + phase₁) - (v * t + phase₀)) - (echo₁ - echo₀)) -
      (u - v) * t| ≤ 2 * ε := by
  have e : (((u * t + phase₁) - (v * t + phase₀)) - (echo₁ - echo₀)) -
      (u - v) * t = (phase₁ - echo₁) - (phase₀ - echo₀) := by ring
  rw [e]
  calc
    |(phase₁ - echo₁) - (phase₀ - echo₀)| ≤
        |(phase₁ - echo₁) - 0| + |0 - (phase₀ - echo₀)| :=
      abs_sub_le _ _ _
    _ ≤ 2 * ε := by
      simp only [sub_zero, zero_sub, abs_neg]
      linarith

theorem full_pair_from_read (w00 w10 w01 w11 anchor : ℝ)
    (equal : w10 = w01) (single : w10 - w00 = anchor)
    (read_zero : (w11 - w01) - (w10 - w00) = 0) :
    w11 - w00 = 2 * anchor := by linarith

end OPH.MamenasVisser.RemovalEcho
