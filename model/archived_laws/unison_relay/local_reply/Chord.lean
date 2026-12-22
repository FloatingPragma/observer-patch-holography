import Mathlib.Data.Real.Sqrt
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# A unit-duration chord in a family of static conformal metrics

The optical time budget is one, q is the squared endpoint separation,
and u is the squared optical radius. These are scalar implications.
The variational interpretation, the clock and endpoint calibration and
the reduction of the Einstein tensor are hypotheses outside this file.
-/

namespace UnisonRelay.LocalReply.Chord

open Set

noncomputable def lapse (R k u : ℝ) : ℝ := (1 + k * R^2) / (1 + k * u)

private theorem radius_sq {R : ℝ} (hr : 0 < R) (hR : R ≤ 1/10) :
    R^2 ≤ 1/100 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hR) (show 0 ≤ 1/10 + R by linarith)]

/-- For fixed optical position inside the wall the lapse strictly increases.
The difference is uniformly bounded even on the wall. -/
theorem lapse_growth {R u k l : ℝ} (hu : 0 ≤ u) (inside : u ≤ R^2)
    (hk : 0 ≤ k) (hkl : k < l) :
    let d := lapse R l u - lapse R k u
    0 ≤ d ∧ d ≤ (l-k)*R^2 ∧ (u < R^2 → 0 < d) := by
  have hl : 0 ≤ l := hk.trans hkl.le
  have hk' : 0 < 1+k*u := by positivity
  have hl' : 0 < 1+l*u := by positivity
  have de : 0 < (1+l*u)*(1+k*u) := mul_pos hl' hk'
  have one : 1 ≤ (1+l*u)*(1+k*u) := by
    nlinarith [mul_nonneg hk hu, mul_nonneg hl hu,
      mul_nonneg (mul_nonneg hk hu) (mul_nonneg hl hu)]
  have eq : lapse R l u - lapse R k u =
      (l-k)*(R^2-u) / ((1+l*u)*(1+k*u)) := by
    unfold lapse
    rw [div_sub_div _ _ hl'.ne' hk'.ne']
    congr 1
    ring
  dsimp only
  rw [eq]
  refine ⟨div_nonneg (mul_nonneg (sub_nonneg.mpr hkl.le)
    (sub_nonneg.mpr inside)) de.le, ?_, ?_⟩
  · apply (div_le_iff₀ de).2
    have bound := mul_le_mul_of_nonneg_left one
      (mul_nonneg (sub_nonneg.mpr hkl.le) (sq_nonneg R))
    nlinarith [mul_nonneg (sub_nonneg.mpr hkl.le) hu]
  · intro strict
    exact div_pos (mul_pos (sub_pos.mpr hkl) (sub_pos.mpr strict)) de

/-- Pointwise comparison on the straight chord, whose squared radius
satisfies R² - u = t(1-t)q. Averaging t(1-t) gives the factor 1/6. -/
theorem chord_lapse {R u k q t : ℝ} (hk : 0 ≤ k)
    (hu : 0 ≤ u) (inside : u ≤ R^2) (segment : R^2-u = t*(1-t)*q) :
    1 + k*(t*(1-t)*q)/(1+k*R^2) ≤ lapse R k u := by
  have den : 0 < 1+k*u := by positivity
  rw [← segment]
  calc
    _ ≤ 1 + k*(R^2-u)/(1+k*u) := by
      apply add_le_add_right
      exact div_le_div_of_nonneg_left (mul_nonneg hk (sub_nonneg.mpr inside))
        den (by nlinarith [mul_nonneg hk (sub_nonneg.mpr inside)])
    _ = lapse R k u := by
      unfold lapse
      rw [add_div' _ _ _ den.ne']
      congr 1
      ring

/-- Flat travel time is too short, and the straight chord at k=4
already has excess proper duration under the scalar trial bound. -/
theorem endpoints {R q : ℝ} (hr : 0 < R) (hR : R ≤ 1/10)
    (hq : 0 < q) (diam : q ≤ 4*R^2) :
    Real.sqrt (1-q) < 1 ∧
    1 < Real.sqrt (1-q) * (1 + 4*q/(6*(1+4*R^2))) := by
  have small : q ≤ 1/25 := by linarith [radius_sq hr hR]
  have pos : 0 < 1-q := by linarith
  have root := Real.sq_sqrt pos.le
  constructor
  · nlinarith
  have coeff : 3*q/5 ≤ 4*q/(6*(1+4*R^2)) := by
    apply (le_div_iff₀ (by positivity : 0 < 6*(1+4*R^2))).2
    nlinarith [mul_nonneg hq.le (sub_nonneg.mpr (radius_sq hr hR))]
  have lower : 1 < Real.sqrt (1-q) * (1 + 3*q/5) := by
    have sq : 1 < (Real.sqrt (1-q) * (1 + 3*q/5))^2 := by
      rw [mul_pow, root]
      nlinarith [mul_pos hq (show 0 < 1-6*q by linarith),
        mul_nonneg pos.le (sq_nonneg q)]
    nlinarith [mul_nonneg (Real.sqrt_nonneg (1-q)) (show 0 ≤ 1+3*q/5 by positivity)]
  exact lower.trans_le (mul_le_mul_of_nonneg_left (add_le_add_right coeff 1)
    (Real.sqrt_nonneg (1-q)))

/-- Conditional root theorem on the whole specified branch, endpoints
included. It does not assert attainment of a time-maximizing curve. -/
theorem unique_parameter {R q : ℝ} (hr : 0 < R) (hR : R ≤ 1/10)
    (hq : 0 < q) (diam : q ≤ 4*R^2) (duration : ℝ → ℝ)
    (cont : ContinuousOn duration (Icc 0 4))
    (strict : StrictMonoOn duration (Icc 0 4))
    (flat : duration 0 = Real.sqrt (1-q))
    (trial : Real.sqrt (1-q) * (1 + 4*q/(6*(1+4*R^2))) ≤ duration 4) :
    ∃! k, k ∈ Icc (0 : ℝ) 4 ∧ duration k = 1 := by
  obtain ⟨low, high⟩ := endpoints hr hR hq diam
  obtain ⟨k, hk, hit⟩ := intermediate_value_Icc (show (0 : ℝ) ≤ 4 by norm_num) cont
    (show (1 : ℝ) ∈ Icc (duration 0) (duration 4) from
      ⟨by rw [flat]; exact low.le, high.le.trans trial⟩)
  exact ⟨k, ⟨hk, hit⟩, fun _ h => strict.injOn h.1 hk (h.2.trans hit.symm)⟩

/-- For inverse lapse F=(1+k*u)/A and b=k/A, the reduction uses
ΔF = 6b, F'/r = 2b, and |∇F|² = 4b²u. Check the normalization
after multiplying density and pressure by 8πG A². -/
theorem normalize_stress {A F b k u : ℝ}
    (value : A*F = 1+k*u) (scale : A*b = k) :
    A^2 * (2*F*(6*b) - 3*(4*b^2*u)) = 12*k ∧
    A^2 * (-4*F*(2*b) + 3*(4*b^2*u)) = -8*k+4*k^2*u := by
  constructor
  · calc
      _ = 12*(A*F)*(A*b) - 12*(A*b)^2*u := by ring
      _ = _ := by rw [value, scale]; ring
  · calc
      _ = -8*(A*F)*(A*b) + 12*(A*b)^2*u := by ring
      _ = _ := by rw [value, scale]; ring

/-- The sign of the areal-radius derivative is positive. Under the
isotropic static stress formula the dominant energy bound holds, but
the strong energy inequality fails for k positive. -/
theorem radial_and_stress {R k u : ℝ} (hr : 0 < R) (hR : R ≤ 1/10)
    (hk : 0 ≤ k) (upper : k ≤ 4) (hu : 0 ≤ u) (inside : u ≤ R^2) :
    0 < 1-k*u ∧ |-8*k+4*k^2*u| ≤ 12*k ∧
    (0 < k → 12*k + 3*(-8*k+4*k^2*u) < 0) := by
  have product : k*u ≤ 4*(1/100) :=
    mul_le_mul upper (inside.trans (radius_sq hr hR)) hu (by norm_num)
  have sign : 0 < 1-k*u := by linarith
  refine ⟨sign, abs_le.mpr ⟨?_, ?_⟩, ?_⟩
  · nlinarith [mul_nonneg (sq_nonneg k) hu]
  · nlinarith [mul_nonneg hk sign.le]
  · intro pos
    nlinarith [mul_pos pos sign]

assert_no_sorry lapse_growth
assert_no_sorry chord_lapse
assert_no_sorry endpoints
assert_no_sorry unique_parameter
assert_no_sorry normalize_stress
assert_no_sorry radial_and_stress

end UnisonRelay.LocalReply.Chord
