import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Scalar comparisons on the two-colour ball. A sign measurement is
chosen for each tangent separately. The optimum is a local Fisher
metric. Assigning it a proper spatial scale, identifying a hand with
proper time and establishing the vacuum equations are separate inputs.
-/
namespace ReciprocalSeam.RecordBall
open Filter Real
open scoped Topology
set_option autoImplicit false

/-- Orthogonal input colours, stay and exchange amplitudes of magnitudes
cos(s/2) and sin(s/2), with the oriented interference convention shown. -/
theorem exchange (s : ℝ) :
    cos (s/2)^2 - sin (s/2)^2 = cos s ∧
    2*sin (s/2)*cos (s/2) = sin s := by
  rw [← Real.cos_two_mul', ← Real.sin_two_mul, mul_div_cancel₀ _ (two_ne_zero : (2:ℝ) ≠ 0)]
  exact ⟨rfl, rfl⟩

theorem complement (s : ℝ) : sin s ^ 2 = 1 - cos s ^ 2 := by
  linarith [Real.sin_sq_add_cos_sq s]

/-- Sign probabilities (1 ± x)/2, with derivatives ±dx/2. -/
theorem binary {x dx : ℝ} (lo : -1 < x) (hi : x < 1) :
    (dx/2)^2 / ((1+x)/2) + (-dx/2)^2 / ((1-x)/2) = dx^2 / (1-x^2) := by
  have p : 0 < 1+x := by linarith
  have n : 0 < 1-x := by linarith
  rw [show 1-x^2 = (1+x)*(1-x) by ring]
  field_simp
  ring

/-- At a mixed marginal r = cos s, dr/ds = −sin s. -/
theorem radial {s : ℝ} (mixed : sin s ≠ 0) :
    (-sin s)^2 / (1-cos s^2) = 1 := by
  rw [← complement, neg_sq, div_self (pow_ne_zero _ mixed)]

/-- An axis (a,b,c) is along the radius, the angular tangent and
the remaining perpendicular direction respectively, up to common
normalization L. The coordinate rates are u = ds and v = |dn|. -/
theorem signReading {a b c L q r u v : ℝ} (axis : L^2 = a^2+b^2+c^2)
    (nz : L ≠ 0) (circle : q^2 = 1-r^2) :
    ((-q*a*u + r*b*v)/L)^2 / (1 - (r*a/L)^2) =
      (-q*a*u + r*b*v)^2 / ((q*a)^2+b^2+c^2) := by
  have e : 1-(r*a/L)^2 = ((q*a)^2+b^2+c^2)/L^2 := by
    rw [div_pow, ← div_self (pow_ne_zero 2 nz), ← sub_div]
    congr 1
    rw [axis, mul_pow, mul_pow, circle]
    ring
  rw [e, div_pow, div_div_div_cancel_right₀ (pow_ne_zero 2 nz)]

/-- Weighted Cauchy with the full nonnegative remainder. -/
theorem signBound {a b c q r u v : ℝ}
    (den : 0 < (q*a)^2+b^2+c^2) :
    (-q*a*u + r*b*v)^2 / ((q*a)^2+b^2+c^2) ≤ u^2 + r^2*v^2 := by
  apply (div_le_iff₀ den).mpr
  have e : (u^2+r^2*v^2)*((q*a)^2+b^2+c^2) - (-q*a*u + r*b*v)^2 =
      (b*u+q*a*r*v)^2 + (c*u)^2 + (c*r*v)^2 := by ring
  linarith only [e, sq_nonneg (b*u+q*a*r*v), sq_nonneg (c*u), sq_nonneg (c*r*v)]

/-- An attaining direction for any tangent with positive metric value.
Its arbitrary common normalization cancels by signReading. -/
theorem signOptimum {q r u v : ℝ} (mixed : q ≠ 0)
    (direction : 0 < u^2+r^2*v^2) :
    ∃ a b c : ℝ, 0 < (q*a)^2+b^2+c^2 ∧
    (-q*a*u + r*b*v)^2 / ((q*a)^2+b^2+c^2) = u^2 + r^2*v^2 := by
  have pos : 0 < (q*(-u))^2+(q*r*v)^2+(0:ℝ)^2 := by
    convert mul_pos (sq_pos_of_ne_zero mixed) direction using 1
    ring
  refine ⟨-u, q*r*v, 0, pos, ?_⟩
  apply (div_eq_iff pos.ne').mpr
  ring

/-- The angular term is r². The sign optimum in radial coordinates
is the spherical line element with r = cos s, q = sin s. -/
theorem spatial {s : ℝ} (mixed : sin s ≠ 0) (u v R : ℝ) :
    R^2 * ((-sin s * u)^2 / (1-cos s^2) + cos s^2*v^2) =
    R^2 * (u^2 + cos s^2*v^2) := by
  rw [mul_pow, ← div_mul_eq_mul_div, radial mixed, one_mul]

theorem shifted (s d : ℝ) : cos (s-d)-cos (s+d) = 2*sin d*sin s := by
  rw [Real.cos_sub, Real.cos_add]
  ring

theorem polarization {s d : ℝ} (ok : sin d ≠ 0) :
    (cos (s-d)-cos (s+d))/(2*sin d) = sin s := by
  rw [shifted, mul_div_cancel_left₀ _ (mul_ne_zero two_ne_zero ok)]

/-- A hand with quadratures proportional to (cos(h/2), p sin(h/2))
has phase a. This form does not require unwrapping its phase. -/
theorem hand {h p a : ℝ} (nz : cos (h/2) ≠ 0)
    (phase : cos (h/2)*sin a = p*sin (h/2)*cos a) :
    sin a = tan (h/2)*p*cos a := by
  rw [Real.tan_eq_sin_div_cos]
  field_simp
  linarith

/-- The signed relative phase is the first hand minus the second.
Require the two individual cosines and the relative cosine nonzero. -/
theorem beat {t pm pp a b : ℝ} (left : sin a = t*pm*cos a)
    (right : sin b = t*pp*cos b) (ca : cos a ≠ 0) (cb : cos b ≠ 0)
    (finite : 1+t^2*pm*pp ≠ 0) :
    tan (a-b) = t*(pm-pp)/(1+t^2*pm*pp) := by
  have re : cos (a-b) = (1+t^2*pm*pp)*(cos a*cos b) := by
    rw [Real.cos_sub, left, right]
    ring
  have im : sin (a-b) = t*(pm-pp)*(cos a*cos b) := by
    rw [Real.sin_sub, left, right]
    ring
  rw [Real.tan_eq_sin_div_cos, im, re]
  field_simp

/-- Relative tangent per pair of weak hand steps. The signed contrast
p₋ − p₊ is measured with the same shift d on the two copies. -/
noncomputable def signal (s d t : ℝ) : ℝ :=
  t * (cos (s-d) - cos (s+d)) / (1 + t^2 * cos (s-d) * cos (s+d))

theorem finiteHand {h s d a b : ℝ} (nz : cos (h/2) ≠ 0)
    (left : cos (h/2)*sin a = cos (s-d)*sin (h/2)*cos a)
    (right : cos (h/2)*sin b = cos (s+d)*sin (h/2)*cos b)
    (ca : cos a ≠ 0) (cb : cos b ≠ 0)
    (finite : 1 + tan (h/2)^2 * cos (s-d) * cos (s+d) ≠ 0) :
    tan (a-b) = signal s d (tan (h/2)) :=
  beat (hand nz left) (hand nz right) ca cb finite

/-- Exact finite-step correction. -/
theorem normalized {s d t : ℝ} (step : t ≠ 0) (shift : sin d ≠ 0) :
    signal s d t / (2*t*sin d) = sin s / (1 + t^2 * cos (s-d) * cos (s+d)) := by
  unfold signal
  rw [shifted, div_right_comm, show t * (2 * sin d * sin s) = (2*t*sin d)*sin s by ring,
    mul_div_cancel_left₀ _ (mul_ne_zero (mul_ne_zero two_ne_zero step) shift)]

/-- Limit per step in the locally calibrated variable t = tan(h/2).
Neither a zero-step measurement nor a clock period is inserted. -/
theorem weakLimit {s d : ℝ} (shift : sin d ≠ 0) :
    Tendsto (fun t => signal s d t / (2*t*sin d)) (𝓝[≠] (0 : ℝ)) (𝓝 (sin s)) := by
  have hd : Continuous (fun t : ℝ => 1 + t^2 * cos (s-d) * cos (s+d)) :=
    continuous_const.add (((continuous_id.pow 2).mul continuous_const).mul continuous_const)
  have den : Tendsto (fun t : ℝ => 1 + t^2 * cos (s-d) * cos (s+d))
      (𝓝[≠] (0 : ℝ)) (𝓝 1) := by
    simpa using (hd.tendsto 0).mono_left
      (nhdsWithin_le_nhds : 𝓝[≠] (0 : ℝ) ≤ 𝓝 0)
  have num : Tendsto (fun _ : ℝ => sin s) (𝓝[≠] (0 : ℝ)) (𝓝 (sin s)) :=
    tendsto_const_nhds
  have lim := num.div den one_ne_zero
  rw [div_one] at lim
  apply lim.congr'
  filter_upwards [self_mem_nhdsWithin] with t ht
  exact (normalized (s := s) (t := t) ht shift).symm

/-- A shell test in the static patch uses a separately established
proper lapse q, area fraction r² and the clock/area field equation. -/
theorem staticTest {A S Λ q r : ℝ} (nz : r ≠ 0)
    (response : q^2 = 1-r^2) (area : S = A*r^2)
    (balance : Λ*S = 12*Real.pi*(1-q^2)) : Λ*A = 12*Real.pi := by
  apply mul_right_cancel₀ (pow_ne_zero 2 nz)
  rw [area, response] at balance
  linarith

/-- Alternatively use the curvature and proper area calibrations
of the same round spatial radius. -/
theorem areaIdentity {R A Λ : ℝ} (pos : 0 < R)
    (area : A = 4*Real.pi*R^2) (vacuum : Λ = 3/R^2) :
    Λ*A = 12*Real.pi := by
  rw [vacuum, area]
  field_simp
  ring

assert_no_sorry exchange
assert_no_sorry complement
assert_no_sorry binary
assert_no_sorry radial
assert_no_sorry signReading
assert_no_sorry signBound
assert_no_sorry signOptimum
assert_no_sorry spatial
assert_no_sorry shifted
assert_no_sorry polarization
assert_no_sorry hand
assert_no_sorry beat
assert_no_sorry finiteHand
assert_no_sorry normalized
assert_no_sorry weakLimit
assert_no_sorry staticTest
assert_no_sorry areaIdentity
end ReciprocalSeam.RecordBall
