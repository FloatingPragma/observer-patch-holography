import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace VacuumPencil

/-- Decreasing secant slopes on the tested segment. -/
def ConcaveOnInterval (a c : ℝ) (f : ℝ → ℝ) : Prop :=
  ∀ x y z, a ≤ x → x < y → y < z → z ≤ c →
    (f z - f y) * (y-x) ≤ (f y - f x) * (z-y)

theorem three_cuts {a b c : ℝ} {f : ℝ → ℝ}
    (hab : a < b) (hbc : b < c) (h : ConcaveOnInterval a c f)
    (left : f b ≤ f a) (right : f b ≤ f c) :
    ∀ x, a ≤ x → x ≤ c → f x = f b := by
  have eq : f a = f b := by
    apply le_antisymm _ left
    by_contra! hlt
    have pos := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hbc)
    have nonneg := mul_nonneg (sub_nonneg.mpr right) (sub_nonneg.mpr hab.le)
    linarith only [h a b c le_rfl hab hbc le_rfl, pos, nonneg]
  have endEq : f c = f b := by
    apply le_antisymm _ right
    by_contra! hlt
    have pos := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hab)
    have slope := h a b c le_rfl hab hbc le_rfl
    rw [eq] at slope
    linarith
  intro x ax xc
  rcases ax.eq_or_lt with rfl|ax
  · exact eq
  rcases xc.eq_or_lt with rfl|xc
  · exact endEq
  rcases lt_trichotomy x b with xb | rfl | bx
  · have lower := h a x b le_rfl ax xb hbc.le
    have upper := h x b c ax.le xb hbc le_rfl
    rw [eq] at lower
    rw [endEq] at upper
    apply le_antisymm
    · by_contra! hlt
      have pos := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hbc)
      linarith
    · by_contra! hlt
      have pos := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hab)
      linarith
  · rfl
  · have lower := h b x c hab.le bx xc le_rfl
    have upper := h a b x le_rfl hab bx xc.le
    rw [eq] at upper
    rw [endEq] at lower
    apply le_antisymm
    · by_contra! hlt
      have pos := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hab)
      linarith
    · by_contra! hlt
      have pos := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr hbc)
      linarith

/-- Constant expansion zero, symmetric optical matrix, nonnegative null Ricci. -/
theorem no_shape {a b d ric : ℝ} (hr : 0 ≤ ric)
    (trace : a^2+2*b^2+d^2+ric = 0) : a=0 ∧ b=0 ∧ d=0 := by
  refine ⟨?_, ?_, ?_⟩ <;> by_contra ne <;>
    have strict := sq_pos_of_ne_zero ne <;> nlinarith

/-- w is tangent and transverse to the common normal/oblique plane.
The two mixed Codazzi components are zero on the totally geodesic patch. -/
theorem oblique {E P D X K Λ s c : ℝ} (cs : c^2+s^2=1) (hs : s ≠ 0)
    (outward : E+2*D+P=0) (inward : E-2*D+P=0)
    (third : E+c^2*P+s^2*X+2*c*D=0)
    (einstein : -E+X+P=Λ) (gauss : K=X) : Λ = 3*K := by
  have hd : D=0 := by linarith
  rw [hd] at third
  have vanish : s^2*(X-P)=0 := by
    linarith only [congrArg (fun a : ℝ => a*P) cs, third, outward, inward]
  have := (mul_eq_zero.mp vanish).resolve_left (pow_ne_zero 2 hs)
  linarith

assert_no_sorry three_cuts
assert_no_sorry no_shape
assert_no_sorry oblique
end VacuumPencil
