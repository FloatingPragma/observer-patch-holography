import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra for sky_tensor.py. The four-coefficient response, shared
moments and measured stationarity are hypotheses. The overall gain remains free. -/

namespace ReciprocalSeam.SkyTensor

noncomputable def slope (a b c d r : ℝ) : ℝ :=
  (a - 2*b - d)*r^2 + b + c + 2*d

noncomputable def M (a b c d L E H m r : ℝ) : ℝ :=
  L*m*slope a b c d r - (c + 3*d)*E + d*H/m

variable {a b c d L E H x y z u v r s : ℝ}

/-- One repeat fixes a product. Its constant term drops out. -/
theorem two (hx : 0 < x) (hy : 0 < y) (hxy : x ≠ y)
    (h : M a b c d L E H x r = M a b c d L E H y r) :
    L*x*y*slope a b c d r = d*H := by
  apply sub_eq_zero.mp
  apply (mul_eq_zero.mp (show (x-y)*(L*x*y*slope a b c d r - d*H) = 0 from ?_)).resolve_left
    (sub_ne_zero.mpr hxy)
  unfold M at h
  field_simp at h
  linarith only [h]

/-- Three epochs on one rim and two on another. No comparison between
different rims is required. The resulting formula also holds for new moments. -/
theorem five (hL : 0 < L) (hH : 0 < H)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z)
    (hu : 0 < u) (hv : 0 < v)
    (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z) (huv : u ≠ v)
    (hrs : r^2 ≠ s^2)
    (p : M a b c d L E H x r = M a b c d L E H y r)
    (q : M a b c d L E H x r = M a b c d L E H z r)
    (t : M a b c d L E H u s = M a b c d L E H v s) :
    d = 0 ∧ c = -b ∧ a = 2*b ∧
      ∀ L' E' H' m R : ℝ, M a b c d L' E' H' m R = b*E' := by
  have h₁ := two hx hy hxy p
  have h₂ := two hx hz hxz q
  have h₃ := two hu hv huv t
  have h₄ : L*x*(y-z)*slope a b c d r = 0 := by linarith only [h₁, h₂]
  have hr := (mul_eq_zero.mp h₄).resolve_left
    (mul_ne_zero (mul_ne_zero hL.ne' hx.ne') (sub_ne_zero.mpr hyz))
  rw [hr, mul_zero] at h₁
  have hd := (mul_eq_zero.mp h₁.symm).resolve_right hH.ne'
  rw [← h₁] at h₃
  have hs := (mul_eq_zero.mp h₃).resolve_left
    (mul_ne_zero (mul_ne_zero hL.ne' hu.ne') hv.ne')
  unfold slope at hr hs
  rw [hd] at hr hs
  have h₅ : (r^2-s^2)*(a-2*b) = 0 := by linarith only [hr, hs]
  have ha := sub_eq_zero.mp ((mul_eq_zero.mp h₅).resolve_left (sub_ne_zero.mpr hrs))
  rw [ha] at hr
  have hc : c = -b := by linarith only [hr]
  refine ⟨hd, hc, ha, ?_⟩
  intro L' E' H' m R
  unfold M slope
  rw [hd, ha, hc, zero_mul, zero_div]
  ring

assert_no_sorry two
assert_no_sorry five

end ReciprocalSeam.SkyTensor
