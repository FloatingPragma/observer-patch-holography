import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite algebra on three static clocks. The areal placements 2s, 3s, 4s,
    common source and vacuum lapse law are hypotheses of this comparison. -/
namespace V5World.ThreeClocks

variable {s M Z12 Z23 Q : ℝ}

private theorem positive (hs : 0 < s) (hs' : s < 1/4) :
    0 < 1-4*s^2 ∧ 0 < 1-9*s^2 ∧ 0 < 1-16*s^2 := by
  have h := mul_pos (show 0 < 1/4-s by linarith) (show 0 < 1/4+s by linarith)
  constructor
  · nlinarith
  constructor <;> nlinarith

/-- Adjacent differences of the same vacuum lapse slopes. -/
theorem slopes (hs : 0 < s) (hs' : s < 1/4)
    (h₁ : Z12 = M * (1/(2*s*(1-4*s^2)) - 1/(3*s*(1-9*s^2))))
    (h₂ : Z23 = M * (1/(3*s*(1-9*s^2)) - 1/(4*s*(1-16*s^2)))) :
    Z12 = M*(1-19*s^2)/(6*s*(1-4*s^2)*(1-9*s^2)) ∧
    Z23 = M*(1-37*s^2)/(12*s*(1-9*s^2)*(1-16*s^2)) := by
  obtain ⟨ha, hb, hc⟩ := positive hs hs'
  have h₂s := mul_pos (mul_pos (show (0:ℝ) < 2 by norm_num) hs) ha
  have h₃s := mul_pos (mul_pos (show (0:ℝ) < 3 by norm_num) hs) hb
  have h₄s := mul_pos (mul_pos (show (0:ℝ) < 4 by norm_num) hs) hc
  rw [h₁, h₂]
  constructor
  · rw [div_sub_div _ _ h₂s.ne' h₃s.ne', ← mul_div_assoc]
    apply (div_eq_div_iff (mul_pos h₂s h₃s).ne'
      (mul_pos (mul_pos (mul_pos (by norm_num) hs) ha) hb).ne').mpr
    ring
  · rw [div_sub_div _ _ h₃s.ne' h₄s.ne', ← mul_div_assoc]
    apply (div_eq_div_iff (mul_pos h₃s h₄s).ne'
      (mul_pos (mul_pos (mul_pos (by norm_num) hs) hb) hc).ne').mpr
    ring

theorem recover (hs : 0 < s) (hs' : s < 1/4)
    (h₁ : Z12 = M*(1-19*s^2)/(6*s*(1-4*s^2)*(1-9*s^2)))
    (h₂ : Z23 = M*(1-37*s^2)/(12*s*(1-9*s^2)*(1-16*s^2))) :
    37*(6*s*(1-4*s^2)*(1-9*s^2))*Z12 -
    19*(12*s*(1-9*s^2)*(1-16*s^2))*Z23 = 18*M := by
  obtain ⟨ha, hb, hc⟩ := positive hs hs'
  have x := (eq_div_iff (mul_pos (mul_pos (mul_pos (by norm_num) hs) ha) hb).ne').mp h₁
  have y := (eq_div_iff (mul_pos (mul_pos (mul_pos (by norm_num) hs) hb) hc).ne').mp h₂
  linarith only [x, y]

theorem simultaneous_null (hs : 0 < s) (hs' : s < 1/4)
    (h₁ : Z12 = M*(1-19*s^2)/(6*s*(1-4*s^2)*(1-9*s^2)))
    (h₂ : Z23 = M*(1-37*s^2)/(12*s*(1-9*s^2)*(1-16*s^2)))
    (z₁ : Z12 = 0) (z₂ : Z23 = 0) : M = 0 := by
  have h := recover hs hs' h₁ h₂
  rw [z₁, z₂] at h
  linarith

theorem bound (hs : 0 < s) (hs' : s < 1/4)
    (h₁ : Z12 = M*(1-19*s^2)/(6*s*(1-4*s^2)*(1-9*s^2)))
    (h₂ : Z23 = M*(1-37*s^2)/(12*s*(1-9*s^2)*(1-16*s^2))) :
    18*|M| ≤ 450*s*(1-9*s^2)*max |Z12| |Z23| := by
  obtain ⟨ha, hb, hc⟩ := positive hs hs'
  let a := 37*(6*s*(1-4*s^2)*(1-9*s^2))
  let b := 19*(12*s*(1-9*s^2)*(1-16*s^2))
  have hp : 0 < a := mul_pos (by norm_num) (mul_pos (mul_pos (mul_pos (by norm_num) hs) ha) hb)
  have hq : 0 < b := mul_pos (by norm_num) (mul_pos (mul_pos (mul_pos (by norm_num) hs) hb) hc)
  have hab : a + b ≤ 450*s*(1-9*s^2) := by
    unfold a b
    linarith only [mul_pos (mul_pos hs (sq_pos_of_pos hs)) hb]
  calc
    18*|M| = |a*Z12 + -(b*Z23)| := by
      rw [← sub_eq_add_neg, show a*Z12 - b*Z23 = 18*M from recover hs hs' h₁ h₂,
          abs_mul, abs_of_pos (show (0:ℝ) < 18 by norm_num)]
    _ ≤ |a*Z12| + |-(b*Z23)| := abs_add_le _ _
    _ = a*|Z12| + b*|Z23| := by rw [abs_neg, abs_mul a Z12, abs_mul b Z23, abs_of_pos hp, abs_of_pos hq]
    _ ≤ (a+b)*max |Z12| |Z23| := by
      rw [add_mul]
      exact add_le_add (mul_le_mul_of_nonneg_left (le_max_left _ _) hp.le)
        (mul_le_mul_of_nonneg_left (le_max_right _ _) hq.le)
    _ ≤ _ := mul_le_mul_of_nonneg_right hab ((abs_nonneg _).trans (le_max_left _ _))

theorem reference (hs : 0 < s) (hs' : s < 1/4)
    (hQ : Q^2 = (1-16*s^2)/(1-9*s^2)) :
    (16-9*Q^2)*s^2 = 1-Q^2 := by
  have h := (eq_div_iff (positive hs hs').2.1.ne').mp hQ
  linarith

/-- Exact squared-clock combinations separate common normalization,
    compact source and uniform curvature on the stipulated areal grid. -/
theorem squared {A B D T H Y : ℝ}
    (ht : T = A-B-4*D) (hh : H = A-(2/3)*B-9*D) (hy : Y = A-B/2-16*D) :
    3*B = 24*H-14*T-10*Y ∧ 9*A = -37*T+84*H-38*Y ∧ 9*D = -T+3*H-2*Y := by
  rw [ht, hh, hy]
  constructor
  · ring
  constructor <;> ring

/-- A held fourth squared reading checks the same three-parameter law. -/
theorem held {A B D T H Y U : ℝ}
    (ht : T = A-B-4*D) (hh : H = A-(2/3)*B-9*D) (hy : Y = A-B/2-16*D)
    (hu : U = A-2*B-D) :
    3*U = 16*T-21*H+8*Y := by
  rw [ht, hh, hy, hu]
  ring

end V5World.ThreeClocks
