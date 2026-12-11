import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic
import ObserverPatchHolography.EinsteinBranch.SharedRecordGravity

/-! Release and exterior source predictions. The radial Hamiltonian and its
carrier are supplied by the spherical-dust control. The shared-source and
deep-profile theorems have separate premises on Reciprocal Seam. -/

namespace GravitySourceChain

open OPH.EinsteinBranch

/-- An interior history has one or two equiprobable exterior completions.
The ordinary interior weight is proportional to that count. A frozen
decoder reads unique completions and tosses a fair coin on ties. For any
normalized tangent, its *signed* error slope fixes the modular charge. -/
theorem signed_recovery_source {I : Type*} [Fintype I] (two : I → Bool)
    (v : I → ℝ) (Z : ℝ) (hZ : 0 < Z) (hv : ∑ i, v i = 0) :
    (∑ i, -(v i * Real.log ((if two i then 2 else 1) / Z))) =
      -2 * Real.log 2 * (∑ i, v i * (if two i then (1/2 : ℝ) else 0)) := by
  have cell (i : I) : -(v i * Real.log ((if two i then 2 else 1) / Z)) =
      v i * Real.log Z + (-2 * Real.log 2) * (v i * (if two i then (1/2 : ℝ) else 0)) := by
    cases hi : two i
    · simp
    · simp [Real.log_div, hZ.ne']
      ring
  simp_rw [cell, Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum, hv, zero_mul, zero_add]

/-- The receiver's error change predicts its luminous Einstein residual
when the region and the finite gravity calibrations belong to this carrier. -/
theorem recovery_to_observer_curvature {I : Type*} [Fintype I] (two : I → Bool)
    (v : I → ℝ) (Z s b a K T Λ η ℓ eb ea es : ℝ)
    (hZ : 0 < Z) (hv : ∑ i, v i = 0) (hη : 0 < η) (hℓ : 0 < ℓ)
    (source : s-b = ∑ i, -(v i * Real.log ((if two i then 2 else 1) / Z)))
    (hb : |b - 2*Real.pi*Quantitative.coefficient ℓ*T| ≤ eb)
    (ha : |a + Quantitative.coefficient ℓ*(K-Λ)| ≤ ea) (hs : |s+η*a| ≤ es) :
    |K-Λ-(2*Real.pi/η)*T +
      (2*Real.log 2*(∑ i, v i * (if two i then (1/2 : ℝ) else 0)))/(η*Quantitative.coefficient ℓ)| ≤
      (eb+η*ea+es)/(η*Quantitative.coefficient ℓ) := by
  have h := SharedRecord.luminous_residual_bound s b a K T Λ η ℓ eb ea es hη hℓ hb ha hs
  rw [source, signed_recovery_source two v Z hZ hv] at h
  convert h using 2
  ring

/-- Masking a normalized family by a preparation-independent flag of weight w
scales its modular first variation by w, including the endpoints. -/
theorem flagged_branch {I : Type*} [Fintype I] (w : ℝ) (p d : I → ℝ)
    (hp : ∀ i, 0 < p i) (hd : ∑ i, d i = 0) :
    (∑ i, -((w*d i) * Real.log (w*p i))) = w * ∑ i, -(d i * Real.log (p i)) := by
  by_cases hw : w = 0
  · simp [hw]
  have term (i : I) : -((w*d i) * Real.log (w*p i)) =
      w * -(d i * Real.log (p i)) - w * Real.log w * d i := by
    rw [Real.log_mul hw (hp i).ne']
    ring
  simp_rw [term, Finset.sum_sub_distrib, ← Finset.mul_sum, hd, mul_zero, sub_zero]

/-- In the two observer records the unreported branch has score j and the
completed branch is stationary. A tagged acquisition with retention p
therefore has omitted score (1-p)j. -/
theorem retained_modular_contrast {I J : Type*} [Fintype I] [Fintype J]
    (p j : ℝ) (a da : I → ℝ) (b db : J → ℝ)
    (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i)
    (hda : ∑ i, da i = 0) (hdb : ∑ i, db i = 0)
    (loss : ∑ i, -(da i * Real.log (a i)) = j)
    (full : ∑ i, -(db i * Real.log (b i)) = 0) :
    (∑ i, -(((1-p)*da i) * Real.log ((1-p)*a i))) +
      (∑ i, -((p*db i) * Real.log (p*b i))) = (1-p)*j := by
  rw [flagged_branch _ _ _ ha hda, flagged_branch _ _ _ hb hdb, loss, full]
  ring

/-- Two matched readers of the same ordinary stress and scale compare the
curvature directly. Their errors add under subtraction. Both area and
stationarity calibrations must hold on their respective records. -/
theorem matched_reader_difference (s b a K eb ea es : Fin 2 → ℝ) (T Λ η ℓ : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ i, |b i - 2*Real.pi*Quantitative.coefficient ℓ*T| ≤ eb i)
    (ha : ∀ i, |a i + Quantitative.coefficient ℓ*(K i-Λ)| ≤ ea i)
    (hs : ∀ i, |s i+η*a i| ≤ es i) :
    |(K 1-K 0) - ((s 1-b 1)-(s 0-b 0))/(η*Quantitative.coefficient ℓ)| ≤
      ((eb 1+η*ea 1+es 1)+(eb 0+η*ea 0+es 0))/(η*Quantitative.coefficient ℓ) := by
  let R := fun i => K i - Λ - (2*Real.pi/η)*T - (s i-b i)/(η*Quantitative.coefficient ℓ)
  have bound (i) : |R i| ≤ (eb i+η*ea i+es i)/(η*Quantitative.coefficient ℓ) :=
    SharedRecord.luminous_residual_bound _ _ _ _ _ _ _ _ _ _ _ hη hℓ (hb i) (ha i) (hs i)
  have eq : (K 1-K 0) - ((s 1-b 1)-(s 0-b 0))/(η*Quantitative.coefficient ℓ) = R 1 - R 0 := by
    dsimp [R]
    ring
  rw [eq, add_div]
  exact (abs_sub (R 1) (R 0)).trans (add_le_add (bound 1) (bound 0))

/-- In a uniform cold component, the relative acceleration of two collinear
released bodies depends only on their separation L. The external spherical
mass law is applied inside the component with its own enclosed mass. -/
theorem uniform_local_tide (G ρ r L : ℝ) :
    -(G*(4*Real.pi*ρ*(r+L)^3/3))/(r+L)^2 -
      (-(G*(4*Real.pi*ρ*r^3/3))/r^2) = -4*Real.pi*G*ρ*L/3 := by
  field_simp
  ring

/-- Hamilton's equations in the probe's proper time give r'=(vE+p)/m
and p'=-(E/m)v'p. Differentiation on the mass shell eliminates both the
probe mass and its momentum from the second derivative of areal radius. -/
theorem proper_radial_acceleration (m E p v dv : ℝ) (hm : m ≠ 0) (hE : E ≠ 0)
    (shell : E^2 = m^2 + p^2) :
    (dv * ((v*E+p)/m) * E + (v*p/E+1) * (-(E/m)*dv*p)) / m = v*dv := by
  calc
    _ = v*dv * (E^2-p^2)/m^2 := by field_simp; ring
    _ = _ := by rw [shell]; field_simp; ring

/-- A carrier with measured or supplied squared speed 2μ/r has this
exterior radial acceleration wherever the profile holds locally. -/
theorem exterior_profile {v : ℝ → ℝ} {r dv μ : ℝ} (hr : r ≠ 0)
    (hv : HasDerivAt v dv r)
    (profile : (fun x => v x * v x) =ᶠ[nhds r] (fun x => 2*μ/x)) :
    v r * dv = -μ/r^2 := by
  have law := ((hasDerivAt_const r (2*μ)).div (hasDerivAt_id r) hr)
  have measured := (hv.mul hv).congr_of_eventuallyEq profile.symm
  have slope := measured.unique law
  dsimp at slope
  linear_combination slope / 2

/-- One exterior coupling acts on the ordinary and extra compact source.
Subtraction isolates the term inferred by the held observer. -/
theorem extra_compact_source (G baryons shared r : ℝ) (hr : r ≠ 0) :
    -(G*(baryons+shared))/r^2 - (-(G*baryons)/r^2) = -(G*shared)/r^2 ∧
    -(G*(baryons+shared))/(2*r)^2 = (-(G*(baryons+shared))/r^2)/4 := by
  constructor <;> field_simp <;> ring

/-- Freeze the ordinary clock's predictor traveller = 1 - home. At fixed
single rates its error is P(00)+P(11)=1-t-h+2P(11). A dust source that
counts P(11) therefore changes its pull by half the change in this error. -/
theorem dust_recovery_pull (G t h c₀ c₁ r : ℝ) :
    -(G*(t+c₁))/r^2 - (-(G*(t+c₀))/r^2) =
      -G*((1-t-h+2*c₁)-(1-t-h+2*c₀))/(2*r^2) := by ring

/-- Applying the same exterior response to the deep-regime enclosed mass
leaves an inverse-distance excess at fixed enclosed baryonic mass. -/
theorem extended_deep_source (G m a r : ℝ) (hG : 0 < G) (hm : 0 ≤ m)
    (ha : 0 ≤ a) (hr : r ≠ 0) :
    G * (r * Real.sqrt (m*a/G)) / r^2 = Real.sqrt (G*m*a)/r := by
  have cert : G * Real.sqrt (m*a/G) = Real.sqrt (G*m*a) := by
    have lhs := Real.sq_sqrt (div_nonneg (mul_nonneg hm ha) hG.le)
    have rhs := Real.sq_sqrt (mul_nonneg (mul_nonneg hG.le hm) ha)
    have eqsq : (G * Real.sqrt (m*a/G))^2 = (Real.sqrt (G*m*a))^2 := by
      rw [mul_pow, lhs, rhs]
      field_simp
    nlinarith [mul_nonneg hG.le (Real.sqrt_nonneg (m*a/G)), Real.sqrt_nonneg (G*m*a)]
  rw [← cert]
  field_simp

/-- A positive excess and the observed speed limits bound the common deep
acceleration scale. The units here are (km/s)^2 per kpc. -/
theorem deep_ring_bounds {A v lo hi b r : ℝ} (hr : 0 < r) (hb : 0 < b)
    (hl : 0 ≤ lo) (hlb : b ≤ lo^2) (below : lo ≤ v) (above : v ≤ hi)
    (profile : (v^2-b)^2 = A*(r*b)) :
    (lo^2-b)^2/(r*b) ≤ A ∧ A ≤ (hi^2-b)^2/(r*b) := by
  have lv := pow_le_pow_left₀ hl below 2
  have vh := pow_le_pow_left₀ (hl.trans below) above 2
  constructor
  · apply (div_le_iff₀ (mul_pos hr hb)).2
    rw [← profile]
    exact pow_le_pow_left₀ (sub_nonneg.mpr hlb) (sub_le_sub_right lv b) 2
  · apply (le_div_iff₀ (mul_pos hr hb)).2
    rw [← profile]
    exact pow_le_pow_left₀ (sub_nonneg.mpr (hlb.trans lv)) (sub_le_sub_right vh b) 2

/-- UGC05764 at 1.45 and 2.90 kpc. The SPARC speeds, quoted errors and
gas plus half-disk squared-speed contributions are fixed catalogue inputs.
Even at five quoted errors there is no shared acceleration constant. -/
theorem ugc05764_two_rings (A v₁ v₂ : ℝ)
    (lo₁ : 48.35 - 5*0.44 ≤ v₁) (hi₁ : v₁ ≤ 48.35 + 5*0.44)
    (lo₂ : 54.55 - 5*0.71 ≤ v₂) (hi₂ : v₂ ≤ 54.55 + 5*0.71)
    (first : (v₁^2 - 227.2649)^2 = A*(1.45*227.2649))
    (second : (v₂^2 - 493.6563)^2 = A*(2.90*493.6563)) : False := by
  have lower := (deep_ring_bounds (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) lo₁ hi₁ first).1
  have upper := (deep_ring_bounds (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) lo₂ hi₂ second).2
  norm_num at lower upper
  linarith

/-- A common nonnegative mixture inherits a lower bound on the two radial responses. -/
theorem two_profile_ratio {a b c x₁ x₂ s₁ s₂ v₁ v₂ : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hx : c*x₁ ≤ x₂) (hs : c*s₁ ≤ s₂)
    (inner : v₁^2 = a*x₁ + b*s₁) (outer : v₂^2 = a*x₂ + b*s₂) :
    c*v₁^2 ≤ v₂^2 := by
  calc
    c*v₁^2 = a*(c*x₁) + b*(c*s₁) := by rw [inner]; ring
    _ ≤ a*x₂ + b*s₂ := add_le_add (mul_le_mul_of_nonneg_left hx ha)
      (mul_le_mul_of_nonneg_left hs hb)
    _ = v₂^2 := outer.symm

/-- UGC05764's two radial shapes already conflict when the disk/gas weight
is anywhere in [0,2]. The common baryon and deep-source coefficients are free. -/
theorem ugc05764_shape (y a b v₁ v₂ : ℝ) (hy : 0 ≤ y) (hy' : y ≤ 2)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (h₁ : 46.15 ≤ v₁) (h₂ : 0 ≤ v₂) (h₂' : v₂ ≤ 58.10)
    (inner : v₁^2 = a*(12.81^2 + y*11.24^2) + b*Real.sqrt (1.45*(12.81^2 + y*11.24^2)))
    (outer : v₂^2 = a*(20.71^2 + y*11.38^2) + b*Real.sqrt (2.90*(20.71^2 + y*11.38^2))) :
    False := by
  let x₁ := 12.81^2 + y*11.24^2
  let x₂ := 20.71^2 + y*11.38^2
  have pos : 0 ≤ x₁ := by dsimp [x₁]; linarith
  have baryon : (33/20)*x₁ ≤ x₂ := by dsimp [x₁, x₂]; linarith
  have radicands : (33/20)^2 * (1.45*x₁) ≤ 2.90*x₂ := by linarith
  have excess : (33/20)*Real.sqrt (1.45*x₁) ≤ Real.sqrt (2.90*x₂) := by
    have bound := Real.sqrt_le_sqrt radicands
    rwa [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 33/20)] at bound
  have shape := two_profile_ratio ha hb baryon excess inner outer
  have lower := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 46.15) h₁ 2
  have upper := pow_le_pow_left₀ h₂ h₂' 2
  linarith

end GravitySourceChain
