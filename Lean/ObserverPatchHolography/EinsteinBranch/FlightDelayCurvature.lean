import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.ByContra
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Bounds on an affine distance from flight delays, and on curvature from three area readings

**What is read, flight delays.** Light and two slower probes run from an observer to one mirror
and back along one radial path. Photogates on a calibration lane give each probe its parameter
`ε = 1 - (v/c)²`, written `a` for the fast probe and `b` for the slow one, `0 < a < b`. For each
probe the observer reads its half-time of flight minus that of light, divided by the parameter.
The readings are intervals, `loA ≤ S(a) ≤ hiA` and `S(b) ≤ hiB`.

**What is assumed, flight delays.** On each portion `i` of the path, of duration `w i` in the
half-time of light, the squared lapse is `x i ≥ 0`, and a probe with parameter `ε` moves with the
speed `u`, `u² = 1 - ε x i`, relative to light. This dispersion law, the static path and the
transfer of the calibrated parameter to the path are supplied premises. The affine distance of
the mirror is `∑ w i * x i`.

**What follows, flight delays.** On one portion, `x/2 ≤ S(a)` and
`b S(a) - a S(b) ≤ (b - a) x / 2` (`local_bounds`). Nonnegative weights keep both inequalities
(`finite_path`), and interval readings give `2 (b loA - a hiB)/(b - a) ≤ distance ≤ 2 hiA`
(`binned_path`, `affine_distance_interval`). No rate of a clock between the stations enters.

**What is read, curvature.** The area radius `F` of a twist-free pencil of light at three affine
positions `a < b < c`.

**What is assumed, curvature.** `F` is positive between the outer positions and obeys
`F'' = -(R + 2 σ²) F / 2` with squared shear `σ² ≥ 0`. A comparison curve `H` with
`k² H < H''` inside lies below `F` at both outer positions.

**What follows, curvature.** A function with `g'' < k² g` inside an interval and nonnegative end
values is positive inside (`strict_comparison`). A middle reading `F b ≤ H b` therefore forces
`R < -2 k²` at some point between the outer positions, for every shear (`observed_deficit`).
-/

open scoped BigOperators

namespace OPH.EinsteinBranch.FlightDelayCurvature

open Set

/-- The second-order coefficient of the normalized delay of a probe with relative speed `y`. -/
private noncomputable def correction (y : ℝ) := (1 + 2/y) / (2 * (1+y)^2)

/-- With `y² = 1 - a x`, the normalized delay `(1/y - 1)/a` is `x/2` plus a nonnegative term of
second order in `x`. -/
private theorem speed_identity {x a y : ℝ} (ha : 0 < a) (hy : 0 < y)
    (law : y^2 = 1-a*x) :
    (1/y-1)/a = x/2 + a*x^2*correction y := by
  have hx : a*x = (1-y)*(1+y) := by nlinarith [law]
  have rep : x = ((1-y)*(1+y))/a := (eq_div_iff ha.ne').2 (by linarith [mul_comm a x])
  rw [rep]
  unfold correction
  have hp : 1+y ≠ 0 := by linarith
  field_simp [ha.ne', hy.ne', hp]
  ring

/-- One portion of the path with squared lapse `x ≥ 0`. A fast probe with parameter `a` has the
relative speed `u`, `u² = 1 - a x`, and a slow probe with `b > a` has `v`, `v² = 1 - b x`. Then
`x/2` is at most the normalized delay of the fast probe, and `b` times that delay minus `a` times
the normalized delay of the slow probe is at most `(b - a) x / 2`. -/
theorem local_bounds {x a b u v : ℝ} (hx : 0 ≤ x) (ha : 0 < a) (hab : a < b)
    (hu : 0 < u) (hv : 0 < v) (fast : u^2 = 1-a*x) (slow : v^2 = 1-b*x) :
    x/2 ≤ (1/u-1)/a ∧ b*((1/u-1)/a) - a*((1/v-1)/b) ≤ (b-a)*x/2 := by
  have hbu : v ≤ u := by
    by_contra! h
    have hsq : u^2 < v^2 := by nlinarith [mul_pos (sub_pos.mpr h) (by linarith : 0 < v+u)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hab.le) hx]
  have inv : 2/u ≤ 2/v := div_le_div_of_nonneg_left (by norm_num) hv hbu
  have den : 2*(1+v)^2 ≤ 2*(1+u)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hbu) (by linarith : 0 ≤ 2+u+v)]
  have monotone : correction u ≤ correction v := by
    unfold correction
    calc
      (1+2/u)/(2*(1+u)^2) ≤ (1+2/v)/(2*(1+u)^2) :=
        div_le_div_of_nonneg_right (by linarith) (by positivity)
      _ ≤ (1+2/v)/(2*(1+v)^2) :=
        div_le_div_of_nonneg_left (by positivity) (by positivity) den
  rw [speed_identity ha hu fast, speed_identity (ha.trans hab) hv slow]
  have posU : 0 ≤ correction u := by unfold correction; positivity
  constructor
  · linarith [mul_nonneg (mul_nonneg ha.le (sq_nonneg x)) posU]
  · nlinarith [mul_nonneg (mul_nonneg (mul_nonneg ha.le (ha.trans hab).le) (sq_nonneg x)) (sub_nonneg.mpr monotone)]

/-- The two bounds of every portion add up over a finite path with nonnegative weights `w i`. -/
theorem finite_path {ι : Type*} (s : Finset ι) (w x fast slow : ι → ℝ) (a b : ℝ)
    (weights : ∀ i ∈ s, 0 ≤ w i)
    (parts : ∀ i ∈ s, x i/2 ≤ fast i ∧ b*fast i-a*slow i ≤ (b-a)*x i/2) :
    (∑ i ∈ s, w i * (x i/2)) ≤ ∑ i ∈ s, w i * fast i ∧
    (∑ i ∈ s, w i * (b*fast i-a*slow i)) ≤ ∑ i ∈ s, w i * ((b-a)*x i/2) := by
  constructor
  · exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (parts i hi).1 (weights i hi))
  · exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (parts i hi).2 (weights i hi))

/-- Interval readings `loA ≤ sA ≤ hiA` and `sB ≤ hiB` of the two summed delays bound the affine
distance: `2 (b loA - a hiB)/(b - a) ≤ distance ≤ 2 hiA`. -/
theorem binned_path {distance a b sA sB loA hiA hiB : ℝ} (ha : 0 < a) (hab : a < b)
    (upper : distance/2 ≤ sA) (lower : b*sA-a*sB ≤ (b-a)*distance/2)
    (readA : loA ≤ sA ∧ sA ≤ hiA) (readB : sB ≤ hiB) :
    2*(b*loA-a*hiB)/(b-a) ≤ distance ∧ distance ≤ 2*hiA := by
  constructor
  · apply (div_le_iff₀ (sub_pos.mpr hab)).2
    nlinarith [mul_nonneg (ha.trans hab).le (sub_nonneg.mpr readA.1),
               mul_nonneg ha.le (sub_nonneg.mpr readB)]
  · linarith [readA.2]

/-- Light and two slower probes timed to one mirror bound its affine distance `∑ w i * x i`.
The hypotheses are the dispersion law of each probe on every portion of the path and interval
readings of the two summed normalized delays. -/
theorem affine_distance_interval {ι : Type*} (s : Finset ι) (w x u v : ι → ℝ)
    {a b loA hiA hiB : ℝ} (ha : 0 < a) (hab : a < b)
    (weights : ∀ i ∈ s, 0 ≤ w i) (lapse : ∀ i ∈ s, 0 ≤ x i)
    (hu : ∀ i ∈ s, 0 < u i) (hv : ∀ i ∈ s, 0 < v i)
    (fast : ∀ i ∈ s, u i ^ 2 = 1 - a * x i) (slow : ∀ i ∈ s, v i ^ 2 = 1 - b * x i)
    (readA : loA ≤ ∑ i ∈ s, w i * ((1 / u i - 1) / a) ∧
      ∑ i ∈ s, w i * ((1 / u i - 1) / a) ≤ hiA)
    (readB : ∑ i ∈ s, w i * ((1 / v i - 1) / b) ≤ hiB) :
    2 * (b * loA - a * hiB) / (b - a) ≤ ∑ i ∈ s, w i * x i ∧
      ∑ i ∈ s, w i * x i ≤ 2 * hiA := by
  have parts := finite_path s w x (fun i => (1 / u i - 1) / a) (fun i => (1 / v i - 1) / b) a b
    weights (fun i hi =>
      local_bounds (lapse i hi) ha hab (hu i hi) (hv i hi) (fast i hi) (slow i hi))
  have upper : (∑ i ∈ s, w i * x i) / 2 ≤ ∑ i ∈ s, w i * ((1 / u i - 1) / a) := by
    have e : (∑ i ∈ s, w i * x i) / 2 = ∑ i ∈ s, w i * (x i / 2) := by
      rw [Finset.sum_div]
      exact Finset.sum_congr rfl (fun i _ => by ring)
    rw [e]
    exact parts.1
  have lower : b * (∑ i ∈ s, w i * ((1 / u i - 1) / a)) -
      a * (∑ i ∈ s, w i * ((1 / v i - 1) / b)) ≤ (b - a) * (∑ i ∈ s, w i * x i) / 2 := by
    have e₁ : b * (∑ i ∈ s, w i * ((1 / u i - 1) / a)) -
        a * (∑ i ∈ s, w i * ((1 / v i - 1) / b)) =
        ∑ i ∈ s, w i * (b * ((1 / u i - 1) / a) - a * ((1 / v i - 1) / b)) := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl (fun i _ => by ring)
    have e₂ : (b - a) * (∑ i ∈ s, w i * x i) / 2 = ∑ i ∈ s, w i * ((b - a) * x i / 2) := by
      rw [Finset.mul_sum, Finset.sum_div]
      exact Finset.sum_congr rfl (fun i _ => by ring)
    rw [e₁, e₂]
    exact parts.2
  exact binned_path ha hab upper lower readA readB

/-- Mean value theorem on `[x, y]` for a function with a derivative at every point of the closed
interval. -/
private theorem secant (f df : ℝ → ℝ) {x y : ℝ} (hxy : x < y)
    (D : ∀ t ∈ Icc x y, HasDerivAt f (df t) t) :
    ∃ z ∈ Ioo x y, df z = (f y - f x)/(y - x) :=
  exists_hasDerivAt_eq_slope f df hxy
    (fun t ht => (D t ht).continuousAt.continuousWithinAt)
    (fun t ht => D t ⟨ht.1.le, ht.2.le⟩)

/-- The derivative of `u ↦ exp (v u)`. -/
private theorem exp_mul_deriv (v t : ℝ) :
    HasDerivAt (fun u => Real.exp (v*u)) (Real.exp (v*t)*v) t := by
  simpa only [id_eq, mul_one] using ((hasDerivAt_id t).const_mul v).exp

/-- Strict comparison on an interval. A function `g` with nonnegative values at `a` and `c` and
with `g'' < k² g` at every point between them is positive at every interior point `b`. -/
theorem strict_comparison (g dg ddg : ℝ → ℝ) (k : ℝ) {a b c : ℝ}
    (ab : a<b) (bc : b<c) (atA : 0≤g a) (atC : 0≤g c)
    (D : ∀ z ∈ Icc a c, HasDerivAt g (dg z) z)
    (DD : ∀ z ∈ Icc a c, HasDerivAt dg (ddg z) z)
    (strict : ∀ z ∈ Ioo a c, ddg z < k^2*g z) : 0<g b := by
  let p := fun x => Real.exp (-k*x)*g x
  let m := fun x => dg x - k*g x
  let dp := fun x => Real.exp (-k*x)*m x
  let h := fun x => Real.exp (k*x)*m x
  let dh := fun x => Real.exp (k*x)*(ddg x - k^2*g x)
  have PD (x : ℝ) (hx : x ∈ Icc a c) : HasDerivAt p (dp x) x := by
    have z := (exp_mul_deriv (-k) x).mul (D x hx)
    convert z using 1
    dsimp [dp,m]
    ring
  have HD (x : ℝ) (hx : x ∈ Icc a c) : HasDerivAt h (dh x) x := by
    have z := (exp_mul_deriv k x).mul ((DD x hx).sub ((D x hx).const_mul k))
    convert z using 1
    dsimp [dh]
    ring
  by_contra! bad
  have pa : 0≤p a := mul_nonneg (Real.exp_pos _).le atA
  have pc : 0≤p c := mul_nonneg (Real.exp_pos _).le atC
  have pb : p b ≤0 := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le bad
  obtain ⟨x,hx,ex⟩ := secant p dp ab (fun t ht => PD t ⟨ht.1,ht.2.trans bc.le⟩)
  obtain ⟨y,hy,ey⟩ := secant p dp bc (fun t ht => PD t ⟨ab.le.trans ht.1,ht.2⟩)
  have nx : dp x ≤0 := ex.trans_le (div_nonpos_of_nonpos_of_nonneg
    (sub_nonpos.mpr (pb.trans pa)) (sub_pos.mpr ab).le)
  have py : 0≤dp y := (div_nonneg (sub_nonneg.mpr (pb.trans pc)) (sub_pos.mpr bc).le).trans_eq ey.symm
  have mx : m x ≤0 := by
    by_contra! pos
    exact (not_lt_of_ge nx) (mul_pos (Real.exp_pos _) pos)
  have my : 0≤m y := by
    by_contra! neg
    exact (not_lt_of_ge py) (mul_neg_of_pos_of_neg (Real.exp_pos _) neg)
  have xy := hx.2.trans hy.1
  obtain ⟨z,hz,ez⟩ := secant h dh xy (fun t ht => HD t ⟨hx.1.le.trans ht.1,ht.2.trans hy.2.le⟩)
  have hneg : dh z < 0 := mul_neg_of_pos_of_neg (Real.exp_pos _)
    (sub_neg.mpr (strict z ⟨hx.1.trans hz.1,hz.2.trans hy.2⟩))
  have hnon : 0≤(h y-h x)/(y-x) := div_nonneg
    (sub_nonneg.mpr ((mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le mx).trans
                     (mul_nonneg (Real.exp_pos _).le my))) (sub_pos.mpr xy).le
  exact (not_lt_of_ge hnon) (ez.symm.trans_lt hneg)

/-- The area radius `F` of a twist-free pencil lies above a comparison curve `H` at the outer
positions `a` and `c`, where `k² H < H''` inside. If the middle reading satisfies `F b ≤ H b`,
then the contraction `R` is below `-2 k²` at some point between `a` and `c`, for every
nonnegative squared shear. -/
theorem observed_deficit (F dF H dH ddH R shearSq : ℝ → ℝ) (k : ℝ) {a b c : ℝ}
    (ab : a<b) (bc : b<c) (left : H a≤F a) (right : H c≤F c) (read : F b≤H b)
    (DF : ∀ z ∈ Icc a c, HasDerivAt F (dF z) z)
    (sachs : ∀ z ∈ Icc a c, HasDerivAt dF (-(R z+2*shearSq z)*F z/2) z)
    (positive : ∀ z ∈ Ioo a c, 0<F z)
    (shear : ∀ z ∈ Ioo a c, 0≤shearSq z)
    (DH : ∀ z ∈ Icc a c, HasDerivAt H (dH z) z)
    (DDH : ∀ z ∈ Icc a c, HasDerivAt dH (ddH z) z)
    (barrier : ∀ z ∈ Ioo a c, k^2*H z < ddH z) :
    ∃ z ∈ Ioo a c, R z < -(2*k^2) := by
  by_contra no
  apply (not_lt_of_ge (sub_nonpos.mpr read))
  apply strict_comparison (fun x => F x-H x) (fun x => dF x-dH x)
    (fun x => -(R x + 2*shearSq x)*F x/2 - ddH x) k ab bc
    (sub_nonneg.mpr left) (sub_nonneg.mpr right)
    (fun z hz => (DF z hz).sub (DH z hz))
    (fun z hz => (sachs z hz).sub (DDH z hz))
  intro z hz
  have source : -(2*k^2)≤R z := le_of_not_gt (fun h => no ⟨z,hz,h⟩)
  have sq := shear z hz
  have upper : -(R z+2*shearSq z)≤2*k^2 := by linarith only [source,sq]
  have multiplied := mul_le_mul_of_nonneg_right upper (positive z hz).le
  have bh := barrier z hz
  nlinarith only [multiplied,bh]

assert_no_sorry local_bounds
assert_no_sorry finite_path
assert_no_sorry binned_path
assert_no_sorry affine_distance_interval
assert_no_sorry strict_comparison
assert_no_sorry observed_deficit

#print axioms local_bounds
#print axioms finite_path
#print axioms binned_path
#print axioms affine_distance_interval
#print axioms strict_comparison
#print axioms observed_deficit

end OPH.EinsteinBranch.FlightDelayCurvature
