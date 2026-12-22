import Mathlib

namespace OPH.MamenasVisser.FullSignShell

/-- A vacuum-fixed right leg annihilates the negative comparison cross term,
    independently of the later left or right endpoint turns. -/
theorem negative_cross_zero {R : Type*} [Ring R] (C F left right : R)
    (vacuumLeg : C*F=C) : left*(1-F)*C*(1-F)*right=0 := by
  have hz : C*(1-F)=0 := by rw [mul_sub,mul_one,vacuumLeg,sub_self]
  calc
    left*(1-F)*C*(1-F)*right = (left*(1-F))*(C*(1-F))*right := by noncomm_ring
    _ = 0 := by rw [hz,mul_zero,zero_mul]

/-- The positive projector acts once on the moving leg when the vacuum
    reference is fixed on its other leg. The factors of two are unnormalized. -/
theorem positive_cross {R : Type*} [Ring R] (C F : R) (vacuumLeg : C*F=C) :
    (1+F)*C*(1+F) = (1+F)*C+(1+F)*C := by
  have h : C*(1+F)=C+C := by rw [mul_add,mul_one,vacuumLeg]
  rw [mul_assoc,h,mul_add]

/-- Native attenuation gives a positive convexity gap at nontrivial modes. -/
theorem attenuation_gap (gain rate : ℝ) :
    gain + gain*rate^2 - 2*(gain*rate) = gain*(1-rate)^2 := by ring

theorem attenuation_cosine_polynomial (gain rate : ℝ) :
    gain*(gain*rate^2)-2*(gain*rate)^2+gain^2 = gain^2*(1-rate^2) := by ring

/-- Every real-frequency temporal recurrence obeys this absolute bound,
    including a zero or negative central contrast. -/
theorem real_recurrence_bound {previous center next theta : ℝ}
    (recurrence : previous+next=2*Real.cos theta*center) :
    |previous+next| ≤ 2*|center| := by
  rw [recurrence,abs_mul,abs_mul,show |(2:ℝ)|=2 by norm_num]
  have h := mul_le_mul_of_nonneg_right (Real.abs_cos_le_one theta) (abs_nonneg center)
  nlinarith

end OPH.MamenasVisser.FullSignShell
