import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Depth tests conditional on the static three-dimensional inverse-distance
kernel. The sphere's uniform angular average has measure dt/2 in the
polar cosine t. No time or gravitational calibration is inferred here. -/

namespace Shuttle.Depth

open Set

/-- Uniform shell of total weight m, radius b and receiver at distance d
from the shell centre. The tests below avoid the surface d = b. -/
noncomputable def shell (m b d : ℝ) : ℝ :=
  m / 2 * ∫ t in (-1 : ℝ)..1, 1 / Real.sqrt (d^2 + b^2 - 2*d*b*t)

theorem average (m b d : ℝ) (hb : 0 < b) (hd : 0 < d) (hne : d ≠ b) :
    shell m b d = m * ((d+b) - |d-b|) / (2*d*b) := by
  let q (t : ℝ) := d^2 + b^2 - 2*d*b*t
  have good (t : ℝ) (ht : t ∈ uIcc (-1 : ℝ) 1) : 0 < q t := by
    rw [uIcc_of_le (by norm_num : (-1 : ℝ) ≤ 1)] at ht
    unfold q
    have h : 0 ≤ 2*d*b*(1-t) := mul_nonneg (by positivity) (sub_nonneg.mpr ht.2)
    nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]
  let f (t : ℝ) := - Real.sqrt (q t) / (d*b)
  have df (t : ℝ) (ht : t ∈ uIcc (-1 : ℝ) 1) :
      HasDerivAt f (1 / Real.sqrt (q t)) t := by
    have dq : HasDerivAt q (-(2*d*b)) t := by
      simpa [q] using ((hasDerivAt_id' t).const_mul (2*d*b)).const_sub (d^2 + b^2)
    have sq := Real.sqrt_pos.mpr (good t ht)
    convert ((dq.sqrt (good t ht).ne').neg.div_const (d*b)) using 1
    field_simp
  have ct : ContinuousOn (fun t => 1 / Real.sqrt (q t)) (uIcc (-1 : ℝ) 1) := by
    apply continuousOn_const.div (Continuous.continuousOn (by unfold q; fun_prop))
    exact fun t ht => (Real.sqrt_pos.mpr (good t ht)).ne'
  unfold shell
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt df ct.intervalIntegrable]
  unfold f
  rw [show q 1 = (d-b)^2 by unfold q; ring, show q (-1) = (d+b)^2 by unfold q; ring,
    Real.sqrt_sq_eq_abs, Real.sqrt_sq (by positivity)]
  field_simp
  ring

theorem outside (m b d : ℝ) (hb : 0 < b) (hd : b < d) :
    shell m b d = m/d := by
  have h := hb.trans hd
  rw [average m b d hb h hd.ne', abs_of_pos (sub_pos.mpr hd)]
  field_simp
  ring

theorem inside (m b d : ℝ) (hb : 0 < b) (hd : 0 < d) (hlt : d < b) :
    shell m b d = m/b := by
  rw [average m b d hb hd hlt.ne, abs_of_neg (sub_neg.mpr hlt)]
  field_simp
  ring

/-- The distance table D may contain every direction. Replacing each
point by a shell about that point leaves every exterior value unchanged. -/
theorem catalogue {X : Type*} {n : ℕ} (m b : Fin n → ℝ) (D : X → Fin n → ℝ)
    (hb : ∀ i, 0 < b i) (hd : ∀ x i, b i < D x i) (x : X) :
    (∑ i, shell (m i) (b i) (D x i)) = ∑ i, m i / D x i :=
  Finset.sum_congr rfl fun i _ => outside _ _ _ (hb i) (hd x i)

/-- One receiver inside two different shells and one outside both.
A fixed positive common gain distinguishes their relative readings. -/
theorem separate (m a b d r g : ℝ) (hm : 0 < m) (h : 0 < d)
    (ha : d < a) (hb : a < b) (hr : b < r) (hg : 0 < g) :
    g * (shell m b d - shell m b r) < g * (shell m a d - shell m a r) := by
  have A := h.trans ha
  have B := A.trans hb
  rw [inside m b d B h (ha.trans hb), inside m a d A h ha,
    outside m b r B hr, outside m a r A (hb.trans hr)]
  exact mul_lt_mul_of_pos_left (sub_lt_sub_right (div_lt_div_of_pos_left hm A hb) _) hg

/-- Relative to a pair of exterior readings with U_near > U_far, the
centre contrast distinguishes two radii even with arbitrary nonzero
gain and common offset, allowed to vary between reconstructions. -/
noncomputable def ratio (u v w c g : ℝ) : ℝ :=
  ((c + g*w) - (c + g*v)) / ((c + g*u) - (c + g*v))

theorem distinguish (u v m a b c e g k : ℝ) (hu : v < u) (hm : 0 < m)
    (ha : 0 < a) (hb : a < b) (hg : g ≠ 0) (hk : k ≠ 0) :
    ratio u v (m/b) c g < ratio u v (m/a) e k := by
  have cancel (w s t : ℝ) (ht : t ≠ 0) : ratio u v w s t = (w-v)/(u-v) := by
    unfold ratio
    rw [show s+t*w-(s+t*v) = t*(w-v) by ring, show s+t*u-(s+t*v) = t*(u-v) by ring]
    exact mul_div_mul_left _ _ ht
  rw [cancel _ _ _ hg, cancel _ _ _ hk]
  exact (div_lt_div_iff_of_pos_right (sub_pos.mpr hu)).mpr
    (sub_lt_sub_right (div_lt_div_of_pos_left hm ha hb) _)

assert_no_sorry distinguish
#print axioms distinguish
assert_no_sorry average
assert_no_sorry catalogue
assert_no_sorry separate
#print axioms catalogue
#print axioms separate

end Shuttle.Depth
