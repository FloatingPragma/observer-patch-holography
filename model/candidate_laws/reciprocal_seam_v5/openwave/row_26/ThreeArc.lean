import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/- The difference S₂ − S₁ of two squared-sine cubics vanishes at the
   three fixed inverse radii. Its quadratic coefficient is Q₂² − Q₁². -/
namespace V5World.ThreeArc

noncomputable def diff (c d e f x : ℝ) := c*x^3 + d*x^2 + e*x + f

variable {a b c d e f : ℝ}

theorem coefficients (hba : b < a) (ha : a < 1)
    (h₁ : diff c d e f 1 = 0) (h₂ : diff c d e f a = 0) (h₃ : diff c d e f b = 0) :
    d = -c*(1+a+b) ∧ e = c*(a+b+a*b) ∧ f = -c*a*b := by
  unfold diff at *
  have reduce (x : ℝ) (hx : x < 1) (h : c*x^3 + d*x^2 + e*x + f = 0) :
      c*(1+x+x^2) + d*(1+x) + e = 0 := by
    apply mul_left_cancel₀ (sub_pos.mpr hx).ne'
    linarith only [h₁, h]
  have pa := reduce a ha h₂
  have pb := reduce b (hba.trans ha) h₃
  have hd : d = -c*(1+a+b) := by
    apply mul_left_cancel₀ (sub_pos.mpr hba).ne'
    linarith only [pa, pb]
  have he : e = c*(a+b+a*b) := by rw [hd] at pa; linarith
  exact ⟨hd, he, by linarith only [hd, he, h₁]⟩

/-- A larger impact gives a greater linear lapse coefficient times Q²
    and strictly increases the squared sine inside the first gap. -/
theorem firstGap (hb : 0 < b) (hba : b < a) (ha : a < 1) (hd : 0 < d)
    (h₁ : diff c d e f 1 = 0) (h₂ : diff c d e f a = 0) (h₃ : diff c d e f b = 0) :
    e < 0 ∧ ∀ x : ℝ, a < x → x < 1 → 0 < diff c d e f x := by
  obtain ⟨hd', he, hf⟩ := coefficients hba ha h₁ h₂ h₃
  have ha' := hb.trans hba
  have hc : 0 < -c := pos_of_mul_pos_left (hd' ▸ hd : 0 < -c*(1+a+b)) (by positivity)
  constructor
  · rw [he]
    exact mul_neg_of_neg_of_pos (neg_pos.mp hc) (by positivity)
  · intro x hx hx'
    rw [show diff c d e f x = -c*(1-x)*(x-a)*(x-b) by
      unfold diff; rw [hd', he, hf]; ring]
    exact mul_pos (mul_pos (mul_pos hc (sub_pos.mpr hx')) (sub_pos.mpr hx))
      (sub_pos.mpr (hba.trans hx))

assert_no_sorry coefficients
assert_no_sorry firstGap

end V5World.ThreeArc
