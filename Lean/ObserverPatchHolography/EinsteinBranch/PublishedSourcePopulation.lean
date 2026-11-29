import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.WrittenPopulation

/-! The readout of an independently resolved fair home bit for every eligible
ordinary post. Each element of the list is one physical appointment. The two
weights on an element allow the same home result to enter both surveys. -/
namespace OPH.EinsteinBranch.PublishedSourcePopulation

/-- Average over both possible home readouts even at an unused appointment. -/
noncomputable def countGenerating : List Bool → ℝ → ℝ
  | [], _ => 1
  | eligible :: tail, z =>
      (countGenerating tail z + (if eligible then z else 1) * countGenerating tail z) / 2

def postCount : List Bool → ℕ
  | [] => 0
  | true :: tail => postCount tail + 1
  | false :: tail => postCount tail

/-- Conditional on the full ordinary tape, each of its posts contributes
zero or one additional mass unit with independent probability one half. -/
theorem conditional_binomial (ordinary : List Bool) (z : ℝ) :
    countGenerating ordinary z = ((1 + z) / 2) ^ postCount ordinary := by
  induction ordinary with
  | nil => simp [countGenerating, postCount]
  | cons flag tail ih =>
    cases flag <;> simp only [countGenerating, postCount, ih, Bool.false_eq_true,
      if_false, if_true, one_mul, pow_succ] <;> ring

/-- Average a terminal observable over every home-bit history, keeping
the two survey weights on the same observed post. -/
noncomputable def readAverage (f : ℝ → ℝ → ℝ) : List (ℝ × ℝ) → ℝ → ℝ → ℝ
  | [], a, b => f a b
  | site :: tail, a, b =>
      (readAverage f tail a b + readAverage f tail (a + site.1) (b + site.2)) / 2

def weight (f : ℝ × ℝ → ℝ) (sites : List (ℝ × ℝ)) : ℝ := (sites.map f).sum

theorem aperture_mean (sites : List (ℝ × ℝ)) (a b : ℝ) :
    readAverage (fun x _ => x) sites a b = a + weight Prod.fst sites / 2 := by
  induction sites generalizing a b with
  | nil => simp [readAverage, weight]
  | cons head tail ih =>
    simp only [readAverage, ih, weight, List.map_cons, List.sum_cons]
    ring

/-- Conditional covariance equals one quarter of the sum of products of
weights at shared addresses, including arbitrary signed survey weights. -/
theorem aperture_mixed_moment (sites : List (ℝ × ℝ)) (a b : ℝ) :
    readAverage (fun x y => x * y) sites a b =
      (a + weight Prod.fst sites / 2) * (b + weight Prod.snd sites / 2)
      + weight (fun site => site.1 * site.2) sites / 4 := by
  induction sites generalizing a b with
  | nil => simp [readAverage, weight]
  | cons head tail ih =>
    simp only [readAverage, ih, weight, List.map_cons, List.sum_cons]
    ring

/-- A fixed positive gain and radius in the pressureless shell law convert
the inferred mean extra stock to the mean magnitude of inward acceleration. -/
theorem mean_extra_pull (sites : List (ℝ × ℝ)) (gain radius : ℝ) :
    gain * readAverage (fun x _ => x) sites 0 0 / radius^2 =
      gain * weight Prod.fst sites / (2 * radius^2) := by
  rw [aperture_mean]
  ring


/-- Subtract the product law with both single-post rates held fixed. The
measurable joint contrast is the covariance times the mixed score. -/
theorem connected_score (t h c s00 s01 s10 s11 : ℝ) :
    ((1-t-h+c)*s00 + (h-c)*s01 + (t-c)*s10 + c*s11) -
      ((1-t)*(1-h)*s00 + (1-t)*h*s01 + t*(1-h)*s10 + t*h*s11) =
        (c-t*h)*(s00-s01-s10+s11) := by ring

/-- Two equally coupled pressureless stocks, compared at the same singles
and exterior radius, differ in inward pull only by their excess joint rate. -/
theorem correlated_pull (g r t h c : ℝ) :
    g*(t+c)/r^2 - g*(t+t*h)/r^2 = g*(c-t*h)/r^2 := by ring

assert_no_sorry conditional_binomial
assert_no_sorry aperture_mean
assert_no_sorry aperture_mixed_moment
assert_no_sorry mean_extra_pull
assert_no_sorry connected_score
assert_no_sorry correlated_pull
#print axioms conditional_binomial
#print axioms aperture_mean
#print axioms aperture_mixed_moment
#print axioms mean_extra_pull
#print axioms connected_score
#print axioms correlated_pull

/-- The two components are the signed rail contrast and its quadrature.
At a nonterminal comparison a fraction q of the quadrature survives. -/
def quarterRead (q : ℝ) : ℕ → ℝ × ℝ
  | 0 => (1,0)
  | n+1 => let p := quarterRead q n; (p.2, -q * p.1)

theorem two_quarter_contrast (q : ℝ) (n : ℕ) :
    (quarterRead q (n+2)).1 = -q * (quarterRead q n).1 := rfl

/-- The masses a,b,c,d are the independently observed probabilities of
terminating at even appointments 2,4,6,8. Odd appointments have zero contrast. -/
noncomputable def oppositeExcess (q a b c d : ℝ) : ℝ :=
  -(a*(quarterRead q 2).1 + b*(quarterRead q 4).1 +
    c*(quarterRead q 6).1 + d*(quarterRead q 8).1)/4

theorem even_stop_contrast (q a b c d : ℝ) :
    oppositeExcess q a b c d = (q*(a-q*b) + q^3*(c-q*d))/4 := by
  norm_num [oppositeExcess, quarterRead]
  ring

theorem ordered_stops_force_positive (q a b c d : ℝ) (hq : 0 < q)
    (h1 : q ≤ 1) (hb : 0 ≤ b) (hd : 0 ≤ d) (hab : b < a) (hcd : d ≤ c) :
    0 < oppositeExcess q a b c d := by
  rw [even_stop_contrast]
  have h1b : q*b ≤ b := by simpa using mul_le_mul_of_nonneg_right h1 hb
  have h1d : q*d ≤ d := by simpa using mul_le_mul_of_nonneg_right h1 hd
  have hpos := mul_pos hq (sub_pos.mpr (lt_of_le_of_lt h1b hab))
  have hnon := mul_nonneg (pow_nonneg hq.le 3) (sub_nonneg.mpr (h1d.trans hcd))
  linarith

noncomputable def fairStopExcess (q : ℝ) : ℝ :=
  (64*q - 16*q^2 + 4*q^3 - q^4)/1024

theorem fair_stop_law (q : ℝ) :
    oppositeExcess q (1/4) (1/16) (1/64) (1/256) = fairStopExcess q := by
  rw [even_stop_contrast]
  unfold fairStopExcess
  ring

theorem coverage_increase (p q : ℝ) (hp : 0 ≤ p) (hpq : p ≤ q) (hq : q ≤ 1) :
    28*(q-p)/1024 ≤ fairStopExcess q - fairStopExcess p := by
  have hp1 := hpq.trans hq
  have hq0 := hp.trans hpq
  have cube : q^3 + q^2*p + q*p^2 + p^3 ≤ (1:ℝ)^3 + 1^2*1 + 1*1^2 + 1^3 := by
    gcongr
  have pos : 0 ≤ q^2 + q*p + p^2 := by positivity
  have bracket : 28 ≤ 64-16*(q+p)+4*(q^2+q*p+p^2)-(q^3+q^2*p+q*p^2+p^3) := by
    norm_num at cube
    linarith
  have scaled := mul_le_mul_of_nonneg_left bracket (sub_nonneg.mpr hpq)
  unfold fairStopExcess
  nlinarith only [scaled]

theorem coverage_sphere_endpoint :
    fairStopExcess 1 - fairStopExcess 0 = 51/1024 ∧
    (1/4)*(fairStopExcess 1 - fairStopExcess 0) = 51/4096 ∧
    (1/4)*(fairStopExcess 1 - fairStopExcess 0)/(2:ℝ)^2 = 51/16384 := by
  norm_num [fairStopExcess]

/-- The two physical mountings of the receiving digit give opposite
native contact work at fixed singles; their equal-weight sum cancels. -/
theorem mounting_energy_contrast (u d : ℝ) :
    u*(1-2*(1/4+d))-u*(1-2*(1/4)) = -2*u*d ∧
    u*(2*(1/4+d))-u*(2*(1/4)) = 2*u*d := by
  constructor <;> ring

/-- Evolution at a particular registered appointment, with an actual
measurement decision. The second component stores the surviving quadrature. -/
def service (read : Bool) (p : ℝ × ℝ) : ℝ × ℝ :=
  (p.2, if read then 0 else -p.1)

def recordedPairs (p : ℝ × ℝ) : List (Bool × Bool) → ℝ × ℝ
  | [] => p
  | (a,b) :: tail => recordedPairs (service b (service a p)) tail

theorem odd_visit_erases (reads : List (Bool × Bool)) (p : ℝ × ℝ) :
    (recordedPairs p reads).1 =
      if true ∈ reads.map Prod.fst then 0 else (-1:ℝ)^reads.length * p.1 := by
  induction reads generalizing p with
  | nil => simp [recordedPairs]
  | cons head tail ih =>
    rcases head with ⟨a,b⟩
    cases a <;> by_cases ht : true ∈ tail.map Prod.fst <;>
      simp [recordedPairs, service, ih, ht, pow_succ]

/-- Each b is the probability of avoiding the source at all odd ticks up
to the indicated appointment. Nestedness alone bounds the mass source. -/
theorem traffic_enclosure (b₁ b₂ b₃ b₄ : ℝ) (h₄ : 0 ≤ b₄)
    (h₃ : b₄ ≤ b₃) (h₂ : b₃ ≤ b₂) (h₁ : b₂ ≤ b₁) :
    3*b₁/64 ≤ (64*b₁-16*b₂+4*b₃-b₄)/1024 ∧
    (64*b₁-16*b₂+4*b₃-b₄)/1024 ≤ b₁/16 := by constructor <;> linarith

/-- A nonnegative mass common to two radii gives at most a 5/4 contrast
in the total multiplier when the two source frequencies lie in [1/2,5/8]. -/
theorem arbitrary_mass_radial_cap {m x y : ℝ} (hm : 0 ≤ m)
    (hx : 1/2 ≤ x) (hy : y ≤ 5/8) :
    1 + m*y ≤ (5/4)*(1 + m*x) := by
  have lower := mul_le_mul_of_nonneg_left hx hm
  have upper := mul_le_mul_of_nonneg_left hy hm
  linarith

assert_no_sorry arbitrary_mass_radial_cap
#print axioms arbitrary_mass_radial_cap
assert_no_sorry two_quarter_contrast
assert_no_sorry even_stop_contrast
assert_no_sorry ordered_stops_force_positive
assert_no_sorry fair_stop_law
assert_no_sorry coverage_increase
assert_no_sorry coverage_sphere_endpoint
assert_no_sorry mounting_energy_contrast
assert_no_sorry odd_visit_erases
assert_no_sorry traffic_enclosure
#print axioms two_quarter_contrast
#print axioms even_stop_contrast
#print axioms ordered_stops_force_positive
#print axioms fair_stop_law
#print axioms coverage_increase
#print axioms coverage_sphere_endpoint
#print axioms mounting_energy_contrast
#print axioms odd_visit_erases
#print axioms traffic_enclosure

/-- Each of the four ordinary word calibrations includes the entire subsequent
material trajectory and receiver. -/
noncomputable def releasedRead (d a b c e : ℝ) : ℝ :=
  (1/4+d)*a + (1/4-d)*b + (1/4-d)*c + (1/4+d)*e

theorem released_contrast (d a b c e : ℝ) :
    releasedRead d a b c e - releasedRead 0 a b c e = d*(a-b-c+e) := by
  unfold releasedRead
  ring

theorem release_mount_reversal (d a b c e : ℝ) :
    (releasedRead d a b c e - releasedRead 0 a b c e) +
    (releasedRead d b a e c - releasedRead 0 b a e c) = 0 := by
  rw [released_contrast, released_contrast]
  ring

/-- All nonnegative receivers retain the density-ratio bounds, including
an arbitrary positive transported-aperture response for each word. -/
theorem positive_transport_enclosure {d a b c e : ℝ} (hd : 0 ≤ d)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (he : 0 ≤ e) :
    (1-4*d)*releasedRead 0 a b c e ≤ releasedRead d a b c e ∧
    releasedRead d a b c e ≤ (1+4*d)*releasedRead 0 a b c e := by
  unfold releasedRead
  constructor <;> nlinarith [mul_nonneg hd (add_nonneg ha he), mul_nonneg hd (add_nonneg hb hc)]

/-- The total sharp energy is a sum of one-rail energies and the binding
discount on the one adjacent word of the facing mounting. -/
theorem sharp_facing_energy (d a b c e binding : ℝ) :
    releasedRead d (a+c) (a+e) (b+c) (b+e-binding) -
    releasedRead 0 (a+c) (a+e) (b+c) (b+e-binding) = -d*binding := by
  rw [released_contrast]
  ring

/-- Each enrolment has two always-unequal internal seams. At most two
favourably oriented crossing seams can change its energy in a single direction. -/
theorem packed_energy_limit {n s d contacts total change : ℝ} (hs : 0 ≤ s)
    (hd : 0 ≤ d) (hcontacts : contacts ≤ 2*n)
    (hstock : s*(2*n + contacts/2) ≤ total)
    (hread : |change| ≤ 2*s*d*contacts) :
    |change| ≤ (4*d/3)*total := by
  have haux : 3/2*contacts ≤ 2*n+contacts/2 := by linarith
  have hbase := (mul_le_mul_of_nonneg_left haux hs).trans hstock
  calc |change| ≤ 2*s*d*contacts := hread
       _ = (4*d/3)*(s*(3/2*contacts)) := by ring
       _ ≤ (4*d/3)*total := mul_le_mul_of_nonneg_left hbase (by positivity)

/-- The exact limits on independent repetitions relative to an ordinary baseline. -/
theorem cooperative_cold_threshold :
    (5/4 : ℝ)^3 < 1139/500 ∧ 1139/500 ≤ (5/4 : ℝ)^4 ∧
    (307/256 : ℝ)^4 < 1139/500 ∧ 1139/500 ≤ (307/256 : ℝ)^5 := by
  norm_num

/-- Local clock inversion on any vacuum gap of a radially stratified body.
k is the squared frequency ratio of the two stationary clocks. -/
theorem vacuum_gap_clock {a b k m : ℝ} (h : k*a*(b-2*m) = b*(a-2*m))
    (hgap : b-k*a ≠ 0) : (1-k)*a*b/(2*(b-k*a)) = m := by
  apply (div_eq_iff (mul_ne_zero (by norm_num) hgap)).2
  linarith only [h]

open scoped BigOperators

/-- The free exchange energy of an arbitrary coherent preparation is bounded
by the maximum number of allowed moves of a recorded configuration. -/
theorem configuration_exchange_cap {ι : Type*} [Fintype ι] [DecidableEq ι]
    (edges : Finset (ι × ι)) (ψ : ι → ℂ) (cap : ℝ)
    (hd : ∀ i, (∑ p ∈ edges, ((if p.1 = i then (1:ℝ) else 0) +
                             (if p.2 = i then (1:ℝ) else 0))) ≤ cap) :
    (∑ p ∈ edges, ‖ψ p.1 - ψ p.2‖^2/2) ≤ cap * ∑ i, ‖ψ i‖^2 := by
  classical
  have individual (a b : ℂ) : ‖a-b‖^2/2 ≤ ‖a‖^2 + ‖b‖^2 := by
    have h := mul_self_le_mul_self (norm_nonneg (a-b)) (norm_sub_le a b)
    nlinarith [sq_nonneg (‖a‖-‖b‖)]
  calc
    _ ≤ ∑ p ∈ edges, (‖ψ p.1‖^2+‖ψ p.2‖^2) :=
      Finset.sum_le_sum fun p _ => individual (ψ p.1) (ψ p.2)
    _ = ∑ i, (∑ p ∈ edges, ((if p.1 = i then (1:ℝ) else 0) +
                           (if p.2 = i then (1:ℝ) else 0))) * ‖ψ i‖^2 := by
      symm
      simp only [Finset.sum_mul, add_mul]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro p _
      simp [Finset.sum_add_distrib, ite_mul]
    _ ≤ ∑ i, cap * ‖ψ i‖^2 :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hd i) (sq_nonneg _)
    _ = _ := (Finset.mul_sum ..).symm

assert_no_sorry configuration_exchange_cap
#print axioms configuration_exchange_cap

/-- On disjoint fair dual-rail digits, every cross-digit occupied edge
has weight one quarter. Internal digit edges cannot be doubly occupied. -/
theorem dense_digit_energy_floor {n degree cross baseline : ℝ}
    (hdegree : degree ≤ 12*n) (hcross : 2*(cross+n) ≤ degree)
    (hb : baseline = 192*n + degree/4 - 65*cross/4) :
    (455/4)*n ≤ baseline := by linarith

/-- An arbitrary state or collective rearrangement in the same blank,
fixed-double sector obeys the native six-neighbour energy ceiling. -/
theorem fixed_inventory_cold_cap {n baseline measured : ℝ}
    (hb : (455/4)*n ≤ baseline) (hs : measured ≤ 198*n) :
    measured ≤ (792/455)*baseline := by linarith

assert_no_sorry dense_digit_energy_floor
assert_no_sorry fixed_inventory_cold_cap
#print axioms dense_digit_energy_floor
#print axioms fixed_inventory_cold_cap

assert_no_sorry released_contrast
assert_no_sorry release_mount_reversal
assert_no_sorry positive_transport_enclosure
assert_no_sorry sharp_facing_energy
assert_no_sorry packed_energy_limit
assert_no_sorry cooperative_cold_threshold
assert_no_sorry vacuum_gap_clock
#print axioms released_contrast
#print axioms release_mount_reversal
#print axioms positive_transport_enclosure
#print axioms sharp_facing_energy
#print axioms packed_energy_limit
#print axioms cooperative_cold_threshold
#print axioms vacuum_gap_clock

/-- The comoving Einstein components of marginally bound radial dust after
the compatible velocity field and its spatial variation are supplied. -/
theorem stratified_dust_tensor {r rx v vx a ax m mx : ℝ} (hr : r ≠ 0)
    (hx : rx ≠ 0) (hspeed : v^2 = 2*m/r)
    (hstrain : v*vx = mx/r-m*rx/r^2)
    (hfall : a = -m/r^2) (hgradient : ax = -mx/r^2+2*m*rx/r^3) :
    (2*r*(v*vx) + v^2*rx)/(r^2*rx) = 2*mx/(r^2*rx) ∧
    -(2*r*a+v^2)/r^2 = 0 ∧
    -(r*ax+a*rx+v*vx)/(r*rx) = 0 := by
  rw [hspeed,hstrain,hfall,hgradient]
  constructor
  · field_simp
    ring
  constructor <;> field_simp <;> ring

/-- The finite difference of two screen masses measures the matter in
the annulus. The endpoint mass errors add even across a vacuum. -/
theorem two_screen_mass_bound {a b ma mb ea eb : ℝ}
    (ha : |a-ma| ≤ ea) (hb : |b-mb| ≤ eb) :
    |(b-a)-(mb-ma)| ≤ eb+ea := by
  calc |(b-a)-(mb-ma)| = |(b-mb)-(a-ma)| := by ring_nf
       _ ≤ |b-mb|+|a-ma| := abs_sub _ _
       _ ≤ eb+ea := add_le_add hb ha

assert_no_sorry stratified_dust_tensor
assert_no_sorry two_screen_mass_bound
#print axioms stratified_dust_tensor
#print axioms two_screen_mass_bound

/-- A conserved Hamiltonian variance is a conserved norm of its residual. -/
theorem transported_residual {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (U H : F →ₗ[ℝ] F) (v : F) (e : ℝ)
    (unitary : ∀ x, ‖U x‖ = ‖x‖) (commute : H (U v) = U (H v)) :
    ‖H (U v) - e • U v‖ = ‖H v - e • v‖ := by
  rw [commute, ← U.map_smul, ← U.map_sub, unitary]

/-- At a native time the difference between the observed contact projection
and its sharp launch value is bounded by the exchange bandwidth and variance. -/
theorem stable_bond_projection {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (v : F) (K P : F →ₗ[ℝ] F) (c k p B sigma : ℝ) (hc : 0 < c)
    (kin : ‖K v - k • v‖ ≤ B)
    (residual : ‖(K v - c • P v) - (k-c*p) • v‖ ≤ sigma) :
    c * ‖P v - p • v‖ ≤ B + sigma := by
  have h : c • (P v - p • v) =
      (K v - k • v) - ((K v - c • P v) - (k-c*p) • v) := by
    simp only [smul_sub, sub_smul, mul_smul]
    abel
  calc
    c * ‖P v - p • v‖ = ‖c • (P v - p • v)‖ := by
      rw [norm_smul, Real.norm_eq_abs, abs_of_pos hc]
    _ ≤ B + sigma := h ▸ (norm_sub_le _ _).trans (add_le_add kin residual)

/-- Combining the four ordinary sharp calibrations leaves a positive excess
of directly readable neighbouring loads at every appointment. -/
theorem bond_population_interval {d a b c e ea eb ec ee : ℝ} (hd : 0 ≤ d)
    (ha : 0 ≤ a) (hua : a ≤ ea) (hb : 0 ≤ b) (hub : b ≤ eb)
    (hc : 0 ≤ c) (huc : c ≤ ec) (he : 1-ee ≤ e) (hue : e ≤ 1) :
    d*(1-ee-eb-ec) ≤ d*(a-b-c+e) ∧ d*(a-b-c+e) ≤ d*(1+ea) :=
  ⟨mul_le_mul_of_nonneg_left (by linarith) hd, mul_le_mul_of_nonneg_left (by linarith) hd⟩

/-- On a crossing seam the symmetric share differs from putting the
diagonal contrast on its occupied end by a directly readable load difference. -/
theorem crossing_energy_share (k a b parity : ℝ) :
    (k*(a+b-2*a*b)+parity)/2 - (k*(a-a*b)+parity/2) = k*(b-a)/2 := by ring

/-- At fixed enclosed tracer count the observed reversal forces actual work
or energy transport, even if the unobserved sub-shell profiles are arbitrary. -/
theorem enclosed_work_lower (early late : ℝ → ℝ) (q a b e l : ℝ)
    (he : Monotone early) (hl : Monotone late)
    (ha : a ≤ q) (hb : q ≤ b) (hreadLate : l ≤ late a) (hreadEarly : early b ≤ e) :
    l-e ≤ late q-early q := by
  exact sub_le_sub (hreadLate.trans (hl ha)) ((he hb).trans hreadEarly)

theorem dust_order_test (mass : ℝ → ℝ) (q a b lo hi : ℝ) (hm : Monotone mass)
    (ha : a ≤ q) (hb : q ≤ b) (hl : lo ≤ mass a) (he : mass b ≤ hi) : lo ≤ hi :=
  hl.trans ((hm (ha.trans hb)).trans he)

/-- Product of the clock-normalised radial null expansions in any
orthonormal spherical screen frame. The rapidity rescales its two legs inversely. -/
theorem spherical_light_product (r v g k m : ℝ) (hk : k ≠ 0)
    (sphere : r*(1+v^2-g^2)=2*m) :
    r*(1+(k*(v+g))*((v-g)/k)) = 2*m := by
  calc
    r*(1+(k*(v+g))*((v-g)/k)) = r*(1+v^2-g^2) := by field_simp; ring
    _ = 2*m := sphere

/-- The common ordinary calibration carries the finite energy lower bound
into an observable difference of null screen records. -/
theorem optical_work_witness {G lo early late x y : ℝ} (hG : 0 ≤ G)
    (work : lo ≤ late-early) (xa : x=2*G*early) (ya : y=2*G*late) :
    2*G*lo ≤ y-x := by
  rw [xa,ya,← mul_sub]
  exact mul_le_mul_of_nonneg_left work (by positivity)

theorem radial_pressure_from_speed {r v a mt : ℝ} (hr : r ≠ 0) (hv : v ≠ 0)
    (accel : v^3+2*r*v*a=2*mt) :
    -(r*a+v^2/2)/r^2 = -mt/(r^2*v) := by
  field_simp
  nlinarith [accel]

/-- The static weak spherical lens bound uses even the energy outside
the aperture. Multiplying the independently established storage limit
requires no choice of a radial source profile. -/
theorem isolated_inventory_lens {L M b cap k : ℝ}
    (hk : 0 ≤ k) (lens : L ≤ k*M) (stock : M ≤ cap*b) : L ≤ k*cap*b := by
  simpa [mul_assoc] using lens.trans (mul_le_mul_of_nonneg_left stock hk)

/-- The observed weak-field limits and the exterior pressure budget give the
coefficient used for the four galaxy stacks, at any permitted radial profile. -/
theorem isolated_weak_inventory {lens interior exterior baseline cap eps eta p : ℝ}
    (hi : 0 ≤ interior) (hext : 0 ≤ exterior) (he : 0 ≤ eps) (hue : eps ≤ 1/1000)
    (hc : 0 ≤ eta) (huc : eta ≤ 1/1000)
    (pseudo : (1-eta)*lens = interior*(1-eta/2)+p)
    (support : p ≤ (1+eps)*exterior) (stock : interior+exterior ≤ cap*baseline) :
    lens ≤ (1001/999)*(cap*baseline) := by
  have hw : eta < 1 := by linarith
  have hk : (1+eps)/(1-eta) ≤ (1001:ℝ)/999 := by
    apply (div_le_iff₀ (by linarith : 0 < 1-eta)).2
    linarith
  have hr := WrittenPopulation.lens_total lens interior exterior p eps eta hi he hc hw pseudo support
  calc
    lens ≤ (1+eps)*(interior+exterior)/(1-eta) := hr
    _ = ((1+eps)/(1-eta))*(interior+exterior) := by ring
    _ ≤ (1001/999)*(interior+exterior) := mul_le_mul_of_nonneg_right hk (add_nonneg hi hext)
    _ ≤ _ := mul_le_mul_of_nonneg_left stock (by norm_num)

assert_no_sorry transported_residual
assert_no_sorry stable_bond_projection
assert_no_sorry bond_population_interval
assert_no_sorry crossing_energy_share
assert_no_sorry enclosed_work_lower
assert_no_sorry dust_order_test
assert_no_sorry spherical_light_product
assert_no_sorry optical_work_witness
assert_no_sorry radial_pressure_from_speed
assert_no_sorry isolated_inventory_lens
assert_no_sorry isolated_weak_inventory
#print axioms transported_residual
#print axioms stable_bond_projection
#print axioms bond_population_interval
#print axioms crossing_energy_share
#print axioms enclosed_work_lower
#print axioms dust_order_test
#print axioms spherical_light_product
#print axioms optical_work_witness
#print axioms radial_pressure_from_speed
#print axioms isolated_inventory_lens
#print axioms isolated_weak_inventory

end OPH.EinsteinBranch.PublishedSourcePopulation
