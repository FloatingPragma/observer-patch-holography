import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar bounds for an optical chord between two points on one shell.
The curve length inequality and the radial Lipschitz estimate are inputs.
The resulting interval concerns the optical radius, before clock conversion. -/

namespace ReciprocalSeam.ChordRadius

/-- The two terms in the length bound come from radial excursion d and
angular separation θ at minimum optical radius m. The comparison to ρ
uses a slope bound K on the full radial interval traversed. -/
theorem squared {θ ρ m K d c : ℝ} (hρ : 0 ≤ ρ)
    (length : (2*d)^2 + θ^2*m^2 ≤ c^2) (reach : ρ ≤ m+K*d) :
    (θ*ρ)^2 ≤ c^2*(1+(θ*K/2)^2) := by
  have h : ρ^2 ≤ (m+K*d)^2 := pow_le_pow_left₀ hρ reach 2
  have f : 0 ≤ 1+(θ*K/2)^2 := by linarith only [sq_nonneg (θ*K/2)]
  linarith only [mul_le_mul_of_nonneg_left h (sq_nonneg θ),
    mul_le_mul_of_nonneg_right length f, sq_nonneg (2*d - (θ*K/2)*(θ*m))]

/-- At a strictly positive separation a vanishing chord forces a
vanishing radius, provided that the two geometric bounds apply. -/
theorem zero {θ ρ m K d : ℝ} (hθ : 0 < θ) (hρ : 0 ≤ ρ)
    (length : (2*d)^2 + θ^2*m^2 ≤ (0 : ℝ)^2) (reach : ρ ≤ m+K*d) :
    ρ = 0 := by
  have h := squared hρ length reach
  have z : (θ*ρ)^2 = 0 := by linarith only [h, sq_nonneg (θ*ρ)]
  exact (mul_eq_zero.mp (sq_eq_zero_iff.mp z)).resolve_left hθ.ne'

/-- The shell arc supplies the upper bound on a shortest chord c.
Given an additive error on its reading y, bound the radius on both sides.
The angle and slope bound here are calibrated inputs. -/
theorem interval {θ ρ m K d c y ε : ℝ}
    (hθ : 0 < θ) (hρ : 0 ≤ ρ) (hc : 0 ≤ c)
    (length : (2*d)^2 + θ^2*m^2 ≤ c^2) (reach : ρ ≤ m+K*d)
    (arc : c ≤ θ*ρ) (reading : |y-c| ≤ ε) :
    max 0 (y-ε)/θ ≤ ρ ∧ ρ ≤ (y+ε)*Real.sqrt (1+(θ*K/2)^2)/θ := by
  obtain ⟨lo,hi⟩ := abs_le.mp reading
  have f : 0 ≤ 1+(θ*K/2)^2 := by linarith only [sq_nonneg (θ*K/2)]
  have h := (Real.le_sqrt (mul_nonneg hθ.le hρ) (mul_nonneg (sq_nonneg c) f)).mpr
    (squared hρ length reach)
  rw [Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq hc] at h
  constructor
  · rw [div_le_iff₀ hθ, mul_comm ρ θ]
    exact max_le (mul_nonneg hθ.le hρ) (by linarith only [hi,arc])
  · rw [le_div_iff₀ hθ, mul_comm ρ θ]
    exact h.trans (mul_le_mul_of_nonneg_right (by linarith only [lo]) (Real.sqrt_nonneg _))

/-- Level 4 control. The two radial readings and a lower bound on the
cosine leave too little length for a triangle with perimeter 3.8. -/
theorem perimeter {a b c w : ℝ}
    (ha : 0.9 ≤ a) (ha' : a ≤ 1.1) (hb : 0.9 ≤ b) (hb' : b ≤ 1.1)
    (cosine : 1/6 ≤ w) (hc : 0 ≤ c)
    (chord : c^2 ≤ 1.1^2*(a^2+b^2-2*w*a*b)) :
    a+b+c < 3.8 := by
  have a₀ : 0 ≤ a := by linarith
  have b₀ : 0 ≤ b := by linarith
  have spread : (a-b)^2 ≤ 0.04 := by
    linarith only [mul_nonneg (show 0 ≤ 0.2-(a-b) by linarith)
      (show 0 ≤ 0.2+(a-b) by linarith)]
  have size : a*b ≤ 1.1*1.1 := mul_le_mul ha' hb' b₀ (by norm_num)
  have short : c^2 < 1.6^2 := by
    linarith only [chord, spread, size,
      mul_le_mul_of_nonneg_right cosine (mul_nonneg a₀ b₀)]
  have bound : c < 1.6 := by
    by_contra! h
    linarith only [short, mul_nonneg (sub_nonneg.mpr h)
      (show 0 ≤ c+1.6 by linarith only [hc])]
  linarith

assert_no_sorry squared
assert_no_sorry zero
assert_no_sorry interval
assert_no_sorry perimeter

end ReciprocalSeam.ChordRadius
