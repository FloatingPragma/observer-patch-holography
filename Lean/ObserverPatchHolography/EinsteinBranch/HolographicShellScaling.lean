import Mathlib
import ObserverPatchHolography.EinsteinBranch.StaticMassFlux

/-! Static radial response of concentric screens. A response is a potential drop
per unit outward source current. The scalar screen port, its subdivision, the
source normalization and its identification with a clock are physical premises. -/
namespace OPH.EinsteinBranch.HolographicShellScaling

/-- For k series segments per channel and k² equal parallel channels, the
whole potential drop at fixed source current is the original drop divided by k. -/
theorem channels (k R j drop flux : ℝ) (hk : 0 < k)
    (series : drop = k * (R*j)) (parallel : flux = k^2*j) :
    drop = (R/k)*flux := by
  rw [series, parallel]
  field_simp

/-- Eliminating a free intermediate screen adds the two link responses.
The right side is nonnegative and vanishes exactly at equal current. -/
theorem series_cost (R S x y : ℝ) (hr : 0 < R) (hs : 0 < S) :
    x^2/(2*R)+y^2/(2*S) - (x+y)^2/(2*(R+S)) =
      (S*x-R*y)^2/(2*R*S*(R+S)) := by
  field_simp [ne_of_gt hr, ne_of_gt hs, ne_of_gt (add_pos hr hs)]
  ring

/-- A source coupled linearly to the same port used by a probe. Completing
the square determines the sign of the source potential at a positive compliance. -/
theorem sourced_minimum (u q M R : ℝ) (hr : 0 < R) :
    u^2/(2*R)+q*M*u + R*(q*M)^2/2 = (u+R*q*M)^2/(2*R) := by
  field_simp [ne_of_gt hr]
  ring

/-- Stationarity at a freely varying interior port equates its two currents. -/
theorem interior_balance (left right eta : ℝ) (h : eta ≠ 0)
    (stationary : eta*(left-right)=0) : left=right := by
  exact sub_eq_zero.mp ((mul_eq_zero.mp stationary).resolve_left h)

/-- The two orders of composing dilations 2 and k determine the whole drop
for this k. Only the four relevant annuli are involved. -/
theorem annulus (k base shell : ℝ)
    (paths : base + shell/2 = shell + base/k) :
    shell = 2*base*(1-1/k) := by
  linarith only [paths, show base / k = base * (1/k) by ring]

/-- A finite set of closure readings suffices for a specified pair r<s.
Error is bounded without extending dyadic measurements to arbitrary radii. -/
theorem annulus_error (base shell k e : ℝ)
    (h : |(base + shell/2) - (shell + base/k)| ≤ e) :
    |shell - 2*base*(1-1/k)| ≤ 2*e := by
  have t : shell-2*base*(1-1/k) = -2*((base+shell/2)-(shell+base/k)) := by ring
  rw [t,abs_mul]
  rw [show |(-2:ℝ)| = 2 by norm_num]
  linarith

/-- Potential per unit input defined on pairs of observed radii. Series addition
and degree -1 homothety select the exterior Green function, including its sign
once measured at one ordinary screen. No prior inverse-radius law is used. -/
theorem radial_green (R : ℝ → ℝ → ℝ)
    (series : ∀ r s t, 0 < r → r < s → s < t → R r t = R r s + R s t)
    (scale : ∀ c r s, 0 < c → 0 < r → r < s → R (c*r) (c*s) = R r s / c)
    {r s : ℝ} (hr : 0 < r) (hrs : r < s) :
    R r s = 2*R 1 2*(1/r-1/s) := by
  let k := s/r
  have hk : 1 < k := (one_lt_div hr).2 hrs
  have hk0 : 0 < k := lt_trans zero_lt_one hk
  have a := series 1 2 (2*k) (by norm_num) (by norm_num) (by linarith)
  have b := series 1 k (k*2) (by norm_num) hk (by linarith)
  rw [mul_comm k 2] at b
  have c := scale 2 1 k (by norm_num) (by norm_num) hk
  have d := scale k 1 2 hk0 (by norm_num) (by norm_num)
  rw [mul_one] at c d
  rw [mul_comm k 2] at d
  have h := annulus k (R 1 2) (R 1 k) (by linarith)
  have large := scale r 1 k hr (by norm_num) hk
  have rsk : r*k=s := by dsimp [k]; field_simp
  rw [mul_one,rsk,h] at large
  rw [large]
  dsimp [k]
  field_simp [ne_of_gt hr, ne_of_gt (lt_trans hr hrs)]

/-- The finite released-probe observable in the static GEM limit is the
negative radial potential secant. It equals the point law at the geometric
mean radius for an exact inverse-radius potential. -/
theorem release_secant {r s G M potential : ℝ} (hr : 0 < r) (hrs : r < s)
    (h : potential = G*M*(1/r-1/s)) :
    -potential/(s-r) = -(G*M)/(r*s) := by
  rw [h]
  field_simp [ne_of_gt hr, ne_of_gt (lt_trans hr hrs), ne_of_gt (sub_pos.mpr hrs)]

/-- Point limit in the effective clock/ruler coordinate. The outward potential
gradient is positive for positive GM, and free release has its negative. -/
theorem potential_derivative (G M offset r : ℝ) (hr : 0 < r) :
    HasDerivAt (fun x : ℝ => offset - (G*M) / x) (G*M / r^2) r := by
  have hd := (hasDerivAt_const r offset).sub
    ((hasDerivAt_const r (G*M)).div (hasDerivAt_id r) hr.ne')
  simpa [id, zero_mul, mul_one, neg_div] using hd

/-- The same linear coupling for source and probe enters twice, so its
sign drops out. The unit radius is the one used in radial_green. -/
theorem common_coupling_inward (q R M r s : ℝ) (hq : q ≠ 0) (hR : 0 < R)
    (hM : 0 < M) (hr : 0 < r) (hs : r < s) :
    -(2*R*q^2*M)/(r*s) < 0 := by
  have h : 0 < s := lt_trans hr hs
  have hq2 : 0 < q^2 := sq_pos_of_ne_zero hq
  exact div_neg_of_neg_of_pos (neg_lt_zero.mpr (by positivity)) (mul_pos hr h)

/-- A fixed four-cell degeneracy cancels between two independently calibrated
inverse temperatures. This identity tests an energy contrast, including its sign. -/
theorem thermal_contrast (b₁ b₂ logOdds₁ logOdds₂ logDeg cost : ℝ)
    (h : b₂ ≠ b₁) (first : logOdds₁=logDeg-b₁*cost)
    (second : logOdds₂=logDeg-b₂*cost) :
    (logOdds₂-logOdds₁)/(b₂-b₁) = -cost := by
  apply (div_eq_iff (sub_ne_zero.mpr h)).2
  rw [first,second]
  ring

/-- Two diagonal cells lose eps of probability to the two off-diagonal cells.
Any sum of local costs cancels exactly. Applied to -log of the joint reference,
the parenthesis is log of the reference cross ratio. -/
theorem hidden_charge (p₀₀ p₀₁ p₁₀ p₁₁ a b c d eps : ℝ) :
    -eps*(p₀₀+a+c) + eps*(p₀₁+a+d) + eps*(p₁₀+b+c) - eps*(p₁₁+b+d)
      = eps*(p₀₁+p₁₀-p₀₀-p₁₁) := by ring

/-- Independent registered copies have additive modular scores on their common support. -/
theorem product_score {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    -Real.log (p*q) = -Real.log p + -Real.log q := by
  rw [Real.log_mul hp.ne' hq.ne']
  ring

/-- At fixed ordinary mass and coupling, a stationary differential weighing
of the complete apparatus includes its support energy. A closed support and
a vanishing field residual leave only the summed energy difference. -/
theorem supported_flux (flux contact support pressure κ : ℝ)
    (balance : pressure = 0)
    (poisson : flux = κ * ((contact + support) + pressure) / 2 + 0) :
    flux = κ * (contact + support) / 2 := by
  have virial : pressure = (0 : ℝ) - 0 := by simpa using balance
  have h := StaticMassFlux.mass_flux flux (contact + support) pressure 0 0 0 κ virial poisson
  linarith

/-- A closed exchange can raise the contact energy without increasing the
whole enclosed source if it draws the same energy from the supports. -/
theorem compensated_contact (flux contact support κ : ℝ)
    (weighed : flux = κ * (contact + support) / 2)
    (closed : support = -contact) : flux = 0 := by
  rw [weighed, closed]
  ring

/-- One constant count-to-active-mass gain must account for both orbital apertures. -/
theorem two_orbits (r s vr2 vs2 gain nr ns : ℝ)
    (inner : r*vr2=gain*nr) (outer : s*vs2=gain*ns) :
    (s*vs2)*nr=(r*vr2)*ns := by rw [inner,outer]; ring

/-- Orbit and deflection on the same cold spherical halo, with a common light
metric. W is the cylinder count (including the two visible caps of each outer
shell), n is the enclosed count. The unknown mass per count cancels. -/
theorem orbit_light (c b deflection r v2 gain W n : ℝ)
    (orbit : r*v2=gain*n) (light : c^2*b*deflection=4*gain*W) :
    (c^2*b*deflection)*n=4*(r*v2)*W := by rw [orbit,light]; ring

end OPH.EinsteinBranch.HolographicShellScaling
