import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional optical tests on one static spherical exterior.
    The common emission interval, clock calibration, nonradial ray,
    local radial directions and null first integrals are physical inputs. -/
namespace V5World.OpticalRay
noncomputable section

/-- With s = sin β the conserved impact and the common clock gain give
    r s = k t. A radial ray gives no such range inversion. -/
theorem radiusRatio {r₀ r s₀ s t₀ t k : ℝ}
    (hr : 0 < r) (ht : 0 < t) (hs : 0 < s₀)
    (h₀ : r₀ * s₀ = k * t₀) (hi : r * s = k * t) :
    r₀ / r = t₀ / t * (s / s₀) := by
  rw [div_mul_div_comm]
  apply (div_eq_div_iff hr.ne' (mul_pos ht hs).ne').mpr
  calc
    _ = r₀ * s₀ * t := by ring
    _ = t₀ * (r * s) := by rw [h₀, hi]; ring
    _ = _ := by ring

/-- x = r₀ / r and t is a positive local interval, before squaring. -/
def Fits (A B C x t : ℝ) : Prop :=
  x^2 * t^2 = A * x^2 - B * x^3 - C

theorem fromLapse {r₀ r A m Λ t : ℝ} (h₀ : 0 < r₀) (hr : 0 < r)
    (ht : t^2 = A * (1 - 2*m/r - Λ*r^2/3)) :
    Fits A (2*A*m/r₀) (A*Λ*r₀^2/3) (r₀/r) t := by
  unfold Fits
  rw [ht]
  field_simp

def coord (x : ℝ) := x + 1/(1+x)
def secant (t₀ x t : ℝ) := (x^2*t^2 - t₀^2)/(x^2-1)

/-- The transformed horizontal coordinate orders positive inverse radii. -/
theorem coord_lt {x y : ℝ} (hy : 0 < y) (hyx : y < x) : coord y < coord x := by
  have hx := hy.trans hyx
  have h : (coord x - coord y) * ((1+x)*(1+y)) = (x-y)*(x+y+x*y) := by
    unfold coord
    field_simp
    ring
  have hp : 0 < (coord x - coord y) * ((1+x)*(1+y)) := by
    rw [h]
    exact mul_pos (sub_pos.mpr hyx) (by positivity)
  exact sub_pos.mp (pos_of_mul_pos_left hp (by positivity))

variable {A B C x y z t₀ t₁ t₂ t₃ : ℝ}

private theorem reduce (hx : 0 < x) (hx₁ : x ≠ 1)
    (h₀ : Fits A B C 1 t₀) (h₁ : Fits A B C x t₁) :
    secant t₀ x t₁ = A - B * coord x := by
  have hn : x^2 - 1 ≠ 0 := by
    rw [show x^2 - 1 = (x - 1) * (1+x) by ring]
    exact mul_ne_zero (sub_ne_zero.mpr hx₁) (by positivity)
  unfold Fits at h₀ h₁
  simp only [one_pow, one_mul, mul_one] at h₀
  apply (div_eq_iff hn).mpr
  rw [h₁, h₀]
  unfold coord
  field_simp
  ring

/-- Input convention: 0 < y < x < 1. -/
def estimate (t₀ x t₁ y t₂ : ℝ) : ℝ × ℝ × ℝ :=
  let d := secant t₀ x t₁
  let b := (secant t₀ y t₂ - d) / (coord x - coord y)
  let a := d + b * coord x
  (a, b, a - b - t₀^2)

/-- Three distinct positive inverse ranges suffice. -/
theorem recover (hy : 0 < y) (hyx : y < x) (hx : x < 1)
    (h₀ : Fits A B C 1 t₀) (h₁ : Fits A B C x t₁) (h₂ : Fits A B C y t₂) :
    estimate t₀ x t₁ y t₂ = (A, B, C) := by
  have h₃ : (secant t₀ y t₂ - secant t₀ x t₁) / (coord x - coord y) = B := by
    apply (div_eq_iff (sub_pos.mpr (coord_lt hy hyx)).ne').mpr
    rw [reduce hy (hyx.trans hx).ne h₀ h₂, reduce (hy.trans hyx) hx.ne h₀ h₁]
    ring
  have h₄ : secant t₀ x t₁ + B * coord x = A := by
    rw [reduce (hy.trans hyx) hx.ne h₀ h₁]; ring
  unfold estimate
  dsimp only
  rw [h₃, h₄]
  unfold Fits at h₀
  simp only [one_pow, one_mul, mul_one] at h₀
  rw [show A - B - t₀^2 = C by linarith]

theorem unique {A' B' C' : ℝ} (hy : 0 < y) (hyx : y < x) (hx : x < 1)
    (h₀ : Fits A B C 1 t₀) (h₁ : Fits A B C x t₁) (h₂ : Fits A B C y t₂)
    (g₀ : Fits A' B' C' 1 t₀) (g₁ : Fits A' B' C' x t₁) (g₂ : Fits A' B' C' y t₂) :
    (A, B, C) = (A', B', C') :=
  (recover hy hyx hx h₀ h₁ h₂).symm.trans (recover hy hyx hx g₀ g₁ g₂)

/-- Test the sign without dividing by the spacing of the transformed readings. -/
theorem massSign (hy : 0 < y) (hyx : y < x) (hx : x < 1)
    (h₀ : Fits A B C 1 t₀) (h₁ : Fits A B C x t₁) (h₂ : Fits A B C y t₂) :
    0 < B ↔ secant t₀ x t₁ < secant t₀ y t₂ := by
  have hp := sub_pos.mpr (coord_lt hy hyx)
  have hs : secant t₀ y t₂ - secant t₀ x t₁ = B * (coord x - coord y) := by
    rw [reduce (hy.trans hyx) hx.ne h₀ h₁, reduce hy (hyx.trans hx).ne h₀ h₂]
    ring
  constructor
  · intro h
    apply sub_pos.mp
    rw [hs]
    exact mul_pos h hp
  · intro h
    have hpos := sub_pos.mpr h
    rw [hs] at hpos
    exact pos_of_mul_pos_left hpos hp.le

/-- A held fourth station tests linear interpolation or extrapolation in coord. -/
theorem fourth (hy : 0 < y) (hyx : y < x) (hx : x < 1)
    (hz : 0 < z) (hz₁ : z ≠ 1)
    (h₀ : Fits A B C 1 t₀) (h₁ : Fits A B C x t₁)
    (h₂ : Fits A B C y t₂) (h₃ : Fits A B C z t₃) :
    (coord x - coord y) * secant t₀ z t₃ =
      (coord z - coord y) * secant t₀ x t₁ + (coord x - coord z) * secant t₀ y t₂ := by
  rw [reduce hz hz₁ h₀ h₃, reduce (hy.trans hyx) hx.ne h₀ h₁,
      reduce hy (hyx.trans hx).ne h₀ h₂]
  ring

assert_no_sorry radiusRatio
assert_no_sorry fromLapse
assert_no_sorry recover
assert_no_sorry unique
assert_no_sorry massSign
assert_no_sorry fourth

open Set Real
open scoped Topology

/-- First integrals for an outward arc. Write u = 1/r, w = cos β and q for the
    impact parameter. The angular coordinate starts at the first station. -/
structure Arc (u w : ℝ → ℝ) (m Λ q b : ℝ) : Prop where
  impact : 0 < q
  radius : ContinuousOn u (Icc 0 b)
  cosine : ContinuousOn w (Icc 0 b)
  pos : ∀ t ∈ Ioo 0 b, 0 < u t
  outward : ∀ t ∈ Ioo 0 b, 0 < w t
  radial : ∀ t ∈ Ioo 0 b, HasDerivAt u (-w t / q) t
  smooth : ∀ t ∈ Ioo 0 b, DifferentiableAt ℝ w t
  null : ∀ t ∈ Ioo 0 b, w t ^ 2 = 1 - q^2 * (u t ^ 2 - 2*m*u t ^ 3 - Λ/3)

variable {u w : ℝ → ℝ} {m Λ q a b : ℝ}

private def velocity (m q : ℝ) (u : ℝ → ℝ) (t : ℝ) :=
  q * (u t - 3*m*(u t)^2)

/-- Differentiating the first integrals removes the uniform curvature.
    An interior turning point would invalidate the cancellation of w. -/
theorem oscillator (h : Arc u w m Λ q b) {t : ℝ} (ht : t ∈ Ioo 0 b) :
    HasDerivAt w (q * (u t - 3*m*(u t)^2)) t ∧
    HasDerivAt (fun s => q * (u s - 3*m*(u s)^2)) ((6*m*u t-1)*w t) t := by
  have du := h.radial t ht
  have dw := (h.smooth t ht).hasDerivAt
  have hq := h.impact.ne'
  constructor
  · have df := ((((du.fun_pow 2).sub ((du.fun_pow 3).const_mul (2*m))).sub_const
      (Λ/3)).const_mul (q^2)).const_sub 1
    have he := (dw.fun_pow 2).unique
      (df.congr_of_eventuallyEq (Filter.eventuallyEq_of_mem (isOpen_Ioo.mem_nhds ht)
        (fun s hs => h.null s hs)))
    have hw := (h.outward t ht).ne'
    have de : deriv w t = q * (u t - 3*m*(u t)^2) := by
      norm_num at he
      field_simp at he
      linarith only [he]
    exact de ▸ dw
  · have df := (du.sub ((du.fun_pow 2).const_mul (3*m))).const_mul q
    convert df using 1
    norm_num
    field_simp
    ring

private def projected (u w : ℝ → ℝ) (m q c t : ℝ) :=
  w t * cos (c-t) + velocity m q u t * sin (c-t)

private theorem projected_deriv (h : Arc u w m Λ q b) (c : ℝ) {t : ℝ}
    (ht : t ∈ Ioo 0 b) :
    HasDerivAt (projected u w m q c) (6*m*u t*w t * sin (c-t)) t := by
  obtain ⟨dw, ddw⟩ := oscillator h ht
  have d := (hasDerivAt_id' t).const_sub c
  have df := (dw.mul d.cos).add (ddw.mul d.sin)
  unfold projected velocity
  convert df using 1
  ring

private theorem projected_continuous (h : Arc u w m Λ q b) (c : ℝ) :
    ContinuousOn (projected u w m q c) (Icc 0 b) := by
  have d : ContinuousOn (fun t : ℝ => c - t) (Icc 0 b) :=
    continuousOn_const.sub continuousOn_id
  exact (h.cosine.mul (continuous_cos.comp_continuousOn d)).add ((continuousOn_const.mul
    (h.radius.sub (continuousOn_const.mul (h.radius.pow 2)))).mul
      (continuous_sin.comp_continuousOn d))

/-- The signed harmonic discrepancy is mass times a strictly positive factor.
    In particular it vanishes at mass zero independently of Λ. -/
theorem harmonic (h : Arc u w m Λ q b) (ha : 0 < a) (hab : a < b) (hb : b < π) :
    ∃ K : ℝ, 0 < K ∧
      w 0 * sin (b-a) + w b * sin a - w a * sin b = m * K := by
  obtain ⟨s, hs, hs'⟩ := exists_hasDerivAt_eq_slope
    (projected u w m q 0) (fun t => 6*m*u t*w t * sin (0-t)) ha
    ((projected_continuous h 0).mono (Icc_subset_Icc le_rfl hab.le))
    (fun t ht => projected_deriv h 0 ⟨ht.1, ht.2.trans hab⟩)
  obtain ⟨t, ht, ht'⟩ := exists_hasDerivAt_eq_slope
    (projected u w m q b) (fun t => 6*m*u t*w t * sin (b-t)) hab
    ((projected_continuous h b).mono (Icc_subset_Icc ha.le le_rfl))
    (fun t ht => projected_deriv h b ⟨ha.trans ht.1, ht.2⟩)
  have hs₀ : s ∈ Ioo 0 b := ⟨hs.1, hs.2.trans hab⟩
  have ht₀ : t ∈ Ioo 0 b := ⟨ha.trans ht.1, ht.2⟩
  have h₁ := (eq_div_iff (sub_pos.mpr ha).ne').mp hs'
  have h₂ := (eq_div_iff (sub_pos.mpr hab).ne').mp ht'
  refine ⟨6 * (a * u s * w s * sin s * sin (b-a) +
    (b-a) * u t * w t * sin (b-t) * sin a), ?_, ?_⟩
  · have hsin (z : ℝ) (hz : 0 < z) (hz' : z < b) :=
      sin_pos_of_pos_of_lt_pi hz (hz'.trans hb)
    have hsp := hsin s hs₀.1 hs₀.2
    have hsa := hsin a ha hab
    have hst := hsin (b-t) (sub_pos.mpr ht.2) (sub_lt_self b ht₀.1)
    have hba := sub_pos.mpr hab
    have hsb := hsin (b-a) hba (sub_lt_self b ha)
    have hus := h.pos _ hs₀
    have hws := h.outward _ hs₀
    have hut := h.pos _ ht₀
    have hwt := h.outward _ ht₀
    positivity
  · simp only [projected, sub_self, sub_zero, zero_sub, sin_neg, cos_neg,
      sin_zero, cos_zero, mul_zero, add_zero, mul_one] at h₁ h₂
    have trig : sin b = sin (b-a) * cos a + cos (b-a) * sin a := by
      rw [← sin_add, sub_add_cancel]
    rw [trig]
    linarith only [congrArg (fun z => z * sin (b-a)) h₁, congrArg (fun z => z * sin a) h₂]

assert_no_sorry oscillator
assert_no_sorry harmonic

end
end V5World.OpticalRay
