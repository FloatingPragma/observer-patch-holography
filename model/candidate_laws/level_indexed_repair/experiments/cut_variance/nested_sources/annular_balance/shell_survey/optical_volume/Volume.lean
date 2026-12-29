import Mathlib
import Mathlib.Util.AssertNoSorry

/-! Finite static shell survey. x is squared lapse in the caller's units.
The two speeds at any stop are local physical speeds divided by light speed. -/
namespace OPH.OpticalShellVolume
open scoped BigOperators

noncomputable def J (u v : ℝ) : ℝ := (u + 2*v)/(u*(u+v)^2)

/-- Exact residual after removing the constant and linear time at reference s. -/
theorem time_residual {u v t z s : ℝ} (hu : 0 < u) (hv : 0 < v)
    (hz : u^2 = 1-t*z) (hs : v^2 = 1-t*s) :
    1/u - 1/v - t*(z-s)/(2*v^3) =
    t^2*(z-s)^2*J u v/(2*v^3) := by
  have h : t*(z-s) = (v-u)*(v+u) := by nlinarith
  rw [show t^2*(z-s)^2=(t*(z-s))^2 by ring, h]
  unfold J
  field_simp [ne_of_gt hu, ne_of_gt hv, ne_of_gt (add_pos hu hv)]
  <;> ring

private theorem monoJ {x y u v : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hxu : x ≤ u) (hyv : y ≤ v) : J u v ≤ J x y := by
  have hu := lt_of_lt_of_le hx hxu
  have hv := lt_of_lt_of_le hy hyv
  have first : J u v ≤ J x v := by
    have a : 1+2*v/u ≤ 1+2*v/x := by
      have hh := div_le_div_of_nonneg_left (show 0 ≤ 2*v by positivity) hx hxu
      linarith
    have b : (x+v)^2 ≤ (u+v)^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hxu) (show 0 ≤ u+x+2*v by positivity)]
    have identity (i : ℝ) (hi : 0 < i) : J i v = (1+2*v/i)/(i+v)^2 := by
      unfold J
      field_simp [ne_of_gt hi, ne_of_gt (add_pos hi hv)]
    rw [identity u hu, identity x hx]
    exact (div_le_div_of_nonneg_right a (by positivity)).trans
      (div_le_div_of_nonneg_left (by positivity) (by positivity) b)
  refine first.trans ?_
  unfold J
  apply (div_le_div_iff₀ (by positivity) (by positivity)).2
  nlinarith [mul_nonneg (sub_nonneg.mpr hyv) (show 0 ≤  x*(x*v+x*y+2*v*y) by positivity)]

/-- Two finite-speed times give an upper bound on squared lapse variation,
on either side of the reference. -/
theorem clock_contrast {a b z s u v U V : ℝ}
    (ha : 0 < a) (hab : a < b) (hz : 0 ≤ z) (hs : 0 ≤ s)
    (hu : 0 < u) (hv : 0 < v) (hU : 0 < U) (hV : 0 < V)
    (ua : u^2 = 1-a*z) (vb : v^2 = 1-b*z) (Ua : U^2 = 1-a*s) (Vb : V^2 = 1-b*s) :
    (3*b*(b-a)/(8*V^3))*(z-s)^2 ≤
    (1/v-1/V) - (b*U^3/(a*V^3))*(1/u-1/U) := by
  have hb := ha.trans hab
  have vu : v ≤ u := by nlinarith [mul_nonneg (sub_nonneg.mpr hab.le) hz, sq_nonneg (u-v)]
  have VU : V ≤ U := by nlinarith [mul_nonneg (sub_nonneg.mpr hab.le) hs, sq_nonneg (U-V)]
  have u1 : u ≤ 1 := by nlinarith [mul_nonneg ha.le hz, sq_nonneg (u-1)]
  have U1 : U ≤ 1 := by nlinarith [mul_nonneg ha.le hs, sq_nonneg (U-1)]
  have ja : (3:ℝ)/4 ≤ J u U := by
    convert monoJ hu hU u1 U1 using 1
    norm_num [J]
  have jb := monoJ hv hV vu VU
  have main : 3*(b-a)/4 ≤ b*J v V - a*J u U := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hab.le) (sub_nonneg.mpr ja),
                mul_nonneg hb.le (sub_nonneg.mpr jb)]
  have ra := time_residual hu hU ua Ua
  have rb := time_residual hv hV vb Vb
  have eqn : (1/v-1/V) - (b*U^3/(a*V^3))*(1/u-1/U) =
      b*(z-s)^2/(2*V^3) * (b*J v V-a*J u U) := by
    linear_combination (norm := field_simp [ne_of_gt ha, ne_of_gt hU, ne_of_gt hV, ne_of_gt hu, ne_of_gt hv] <;> ring) rb - (b*U^3/(a*V^3))*ra
  rw [eqn]
  convert mul_le_mul_of_nonneg_left main (show 0 ≤ b*(z-s)^2/(2*V^3) by positivity) using 1 <;> ring

/-- The same measured clock contrast also controls the fast probe's affine tangent error. -/
theorem fast_affine {a b z s u v U V : ℝ}
    (ha : 0 < a) (hab : a < b) (hz : 0 ≤ z) (hs : 0 ≤ s)
    (hu : 0 < u) (hv : 0 < v) (hU : 0 < U) (hV : 0 < V)
    (ua : u^2 = 1-a*z) (vb : v^2 = 1-b*z) (Ua : U^2 = 1-a*s) (Vb : V^2 = 1-b*s) :
    0 ≤ 1/u-1/U-a*(z-s)/(2*U^3) ∧
    (b-a)*(b*U^3/(a*V^3))*(1/u-1/U-a*(z-s)/(2*U^3)) ≤
    a*((1/v-1/V) - (b*U^3/(a*V^3))*(1/u-1/U)) := by
  have hb := ha.trans hab
  have vu : v ≤ u := by nlinarith [mul_nonneg (sub_nonneg.mpr hab.le) hz, sq_nonneg (u-v)]
  have VU : V ≤ U := by nlinarith [mul_nonneg (sub_nonneg.mpr hab.le) hs, sq_nonneg (U-V)]
  have jb := monoJ hv hV vu VU
  have ra := time_residual hu hU ua Ua
  have rb := time_residual hv hV vb Vb
  constructor
  · rw [ra]
    unfold J
    positivity
  · have diff : a*((1/v-1/V) - (b*U^3/(a*V^3))*(1/u-1/U))
          -(b-a)*(b*U^3/(a*V^3))*(1/u-1/U-a*(z-s)/(2*U^3))
          = a*b^2*(z-s)^2/(2*V^3)*(J v V-J u U) := by
      linear_combination (norm := field_simp [ne_of_gt ha, ne_of_gt hU, ne_of_gt hV,
          ne_of_gt hu, ne_of_gt hv] <;> ring)
          a*rb - (b*(b*U^3/(a*V^3)))*ra
    linarith [mul_nonneg (show 0 ≤ a*b^2*(z-s)^2/(2*V^3) by positivity) (sub_nonneg.mpr jb)]

/-- Pointwise error of the affine-in-squared-lapse approximation to spatial volume. -/
theorem volume_remainder {n r : ℝ} (hn : 0 ≤ n) (hr : 0 < r) :
    0 ≤ n^3 - (3*r*n^2-r^3)/2 ∧
    n^3 - (3*r*n^2-r^3)/2 ≤ (n^2-r^2)^2/(2*r) := by
  constructor
  · nlinarith [mul_nonneg (sq_nonneg (n-r)) (show 0 ≤ 2*n+r by positivity)]
  · apply (le_div_iff₀ (by positivity)).2
    nlinarith [mul_nonneg (sq_nonneg n) (sq_nonneg (n-r))]

/-- The excess over the affine volume estimate, summed over a positive-weight
band, is bounded by the observed sum of the two-speed contrasts. -/
theorem finite_remainder {ι : Type*} (cells : Finset ι) (w n c : ι → ℝ) (r k : ℝ)
    (hr : 0 < r) (hk : 0 < k) (hw : ∀ i ∈ cells, 0 ≤ w i) (hn : ∀ i ∈ cells, 0 ≤ n i)
    (clock : ∀ i ∈ cells, k*((n i)^2-r^2)^2 ≤ c i) :
    (∑ i ∈ cells, w i*((n i)^3-(3*r*(n i)^2-r^3)/2)) ≤
      (∑ i ∈ cells, w i*c i)/(2*r*k) := by
  apply (le_div_iff₀ (by positivity)).2
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  have e := (volume_remainder (hn i hi) hr).2
  have e' := (le_div_iff₀ (show 0 < 2*r by positivity)).mp e
  have bound := (mul_le_mul_of_nonneg_left e' hk.le).trans (clock i hi)
  convert mul_le_mul_of_nonneg_left bound (hw i hi) using 1 <;> ring

/-- A uniform lower affine-distance reading L allows a varying transverse
area lower bound B_i. This is the sharp weighted Hölder bound when t²D = L. -/
theorem finite_lower {ι : Type*} (cells : Finset ι) (w n B : ι→ℝ) (t L : ℝ)
    (hw : ∀i ∈ cells, 0 ≤ w i) (hn : ∀i ∈ cells, 0 ≤ n i) (hB : ∀i ∈ cells, 0 < B i)
    (ht : 0 < t) (hL : L≤∑ i ∈ cells,w i*(n i)^2)
    (cal : t^2*(∑ i ∈ cells,w i/(B i)^2)=L) :
    t*L ≤ ∑ i ∈ cells,w i*B i*(n i)^3 := by
  have step : (∑ i ∈ cells, ((3*t)*(w i*(n i)^2) - t^3*(w i/(B i)^2))) ≤
      ∑ i ∈ cells,2*(w i*B i*(n i)^3) := by
    apply Finset.sum_le_sum
    intro i hi
    have bi := hB i hi
    have r := (volume_remainder (hn i hi) (div_pos ht bi)).1
    have m := mul_nonneg (mul_nonneg (hw i hi) bi.le) r
    field_simp [bi.ne'] at m ⊢
    nlinarith
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum] at step
  nlinarith [mul_le_mul_of_nonneg_left hL ht.le, congrArg (fun x:ℝ => t*x) cal]

/-- A supplied or ballistic lapse cap and an upper optical area give the other endpoint. -/
theorem finite_upper {ι : Type*} (cells : Finset ι) (w n B : ι→ℝ) (N A U : ℝ)
    (hw : ∀i ∈ cells, 0 ≤ w i) (hn : ∀i ∈ cells, 0 ≤ n i ∧ n i ≤ N)
    (hB : ∀i ∈ cells, 0 ≤ B i ∧ B i ≤ A) (hN : 0 ≤ N) (hA : 0 ≤ A)
    (hU : (∑ i ∈ cells,w i*(n i)^2)≤U) :
    (∑ i ∈ cells,w i*B i*(n i)^3) ≤ A*N*U := by
  calc
    _ ≤ ∑ i ∈ cells, (A*N)*(w i*(n i)^2) := by
      apply Finset.sum_le_sum
      intro i hi
      have p := mul_le_mul (hB i hi).2 (hn i hi).2 (hn i hi).1 hA
      nlinarith [mul_nonneg (mul_nonneg (hw i hi) (sq_nonneg (n i))) (sub_nonneg.mpr p)]
    _ = _ := Finset.mul_sum .. |>.symm
    _ ≤ _ := mul_le_mul_of_nonneg_left hU (mul_nonneg hA hN)

assert_no_sorry clock_contrast
assert_no_sorry fast_affine
assert_no_sorry finite_remainder
assert_no_sorry volume_remainder
assert_no_sorry finite_lower
assert_no_sorry finite_upper
end OPH.OpticalShellVolume
