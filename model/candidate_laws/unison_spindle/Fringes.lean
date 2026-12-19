import ObserverPatchHolography.EinsteinBranch.TwoFrequencyClock

/-! Convert a full-rank panel of exact binary probabilities into the two
zero-deficit premises. Rank and the common conditional time law are inputs.
A single realization of each binary variable supplies neither equality. -/
namespace Spindle
open MeasureTheory OPH.EinsteinBranch.TwoFrequencyClock
noncomputable section

def harmonics (μ : Measure ℝ) (l h t : ℝ) : Fin 3 × Bool → ℝ :=
  fun i =>
    let g : ℝ := ![l, h, h-l] i.1
    if i.2 then ∫ x, Real.sin (g * (x-t)) ∂μ
    else ∫ x, 1 - Real.cos (g * (x-t)) ∂μ

/-- Rephase any measured cosine and sine pair about the proposed appointment. -/
theorem rephase (a b x t : ℝ) :
    (a * Real.cos x + b * Real.sin x) - (a * Real.cos t + b * Real.sin t) =
    -(a * Real.cos t + b * Real.sin t) * (1 - Real.cos (x-t)) +
      (b * Real.cos t - a * Real.sin t) * Real.sin (x-t) := by
  rw [Real.cos_sub, Real.sin_sub]
  linear_combination -(a * Real.cos x + b * Real.sin x) * (Real.sin_sq_add_cos_sq t)

/-- Six independent columns suffice for one common random elapsed time.
The detector map sends the rephased moments to probability differences. -/
theorem of_probabilities {ι : Type} (μ : Measure ℝ) (l h t : ℝ)
    (hl : l ≠ 0) (hr : Irrational (h / l))
    (il : Integrable (fun x : ℝ => 1 - Real.cos (l*(x-t))) μ)
    (ih : Integrable (fun x : ℝ => 1 - Real.cos (h*(x-t))) μ)
    (D : (Fin 3 × Bool → ℝ) →ₗ[ℝ] (ι → ℝ)) (full : Function.Injective D)
    (measured nominal : ι → ℝ)
    (response : measured - nominal = D (harmonics μ l h t))
    (agreement : measured = nominal) :
    ∀ᵐ x ∂μ, x = t := by
  have zero : harmonics μ l h t = 0 := by
    apply full
    rw [← response, agreement, sub_self, map_zero]
  apply common_random_time μ l h t hl hr il ih
  · simpa [harmonics] using congrFun zero (0, false)
  · simpa [harmonics] using congrFun zero (1, false)

assert_no_sorry rephase
assert_no_sorry of_probabilities
end
end Spindle

namespace Spindle.Radar

/-- Two physically missed packets, one in either direction. The cutoffs and the
emissions can differ at each event. Only the self import bounds them here. -/
theorem missed {e a b f c t₂ t₃ d : ℝ}
    (m : b < e + d) (n : c < f + d)
    (self : e ≤ a) (other : f ≤ b) (early : a ≤ t₂) (late : t₃ ≤ c) :
    t₃ - t₂ < 2*d := by
  linarith

/-- Divide optical lengths by the optical interval from event 2 to event 3.
If the late relay budget is no larger than that interval, both reported
misses cannot be physical. -/
theorem obstruction {d early budget : ℝ} (hm : early < 2*d)
    (hl : 2*d ≤ budget) (hs : budget ≤ early) : False := by
  linarith

/-- Exponential optical chart about a comoving receiver. The remaining
optical interval at 2 is the distance unit. The late packet chain bounds
the duration of an immediate return at 2, in receiver periods. -/
theorem early_echo {α u r b : ℝ} (positive : 0 < α)
    (echo : 1 - Real.exp (-(α*u)) = 2*r) (chain : 2*r ≤ b) (left : b < 1) :
    u ≤ -Real.log (1-b) / α := by
  have h : 1-b ≤ Real.exp (-(α*u)) := by linarith
  have g := Real.log_le_log (by linarith : 0 < 1-b) h
  rw [Real.log_exp] at g
  apply (le_div_iff₀ positive).2
  nlinarith

assert_no_sorry missed
assert_no_sorry obstruction
assert_no_sorry early_echo
end Spindle.Radar

namespace Spindle.Detector

/-- Clipping the reference probability p to an interval containing q
puts the calibrated alternative r between the two. -/
theorem clipped {p q l u : ℝ} (a : l ≤ q) (b : q ≤ u) :
    (q - max l (min u p)) * (p - max l (min u p)) ≤ 0 := by
  rcases le_total u p with h | h
  · rw [min_eq_left h, max_eq_right (a.trans b)]
    exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)
  rw [min_eq_right h]
  rcases le_total p l with g | g
  · rw [max_eq_left g]
    exact mul_nonpos_of_nonneg_of_nonpos (by linarith) (by linarith)
  rw [max_eq_right g, sub_self, mul_zero]

/-- One conditional step of the sign test. This holds even if the route
depends on earlier results, provided the current probability stays in range. -/
theorem sign_factor {p q r : ℝ} (lo : 0 < r) (hi : r < 1)
    (sep : (q-r)*(p-r) ≤ 0) :
    q*(p/r) + (1-q)*((1-p)/(1-r)) ≤ 1 := by
  have pos : 0 < 1-r := by linarith
  field_simp
  nlinarith

assert_no_sorry clipped
assert_no_sorry sign_factor
end Spindle.Detector

namespace Spindle.Detector

/-- Squared affinities multiply for independent binary questions. Bound
the joint deficit by adding the individual squared angle bounds. -/
theorem joint_deficit {ι : Type*} (I : Finset ι) (f e : ι → ℝ)
    (pos : ∀ i ∈ I, 0 ≤ f i) (small : ∀ i ∈ I, f i ≤ 1)
    (loss : ∀ i ∈ I, 1 - f i ≤ e i ^ 2) :
    1 - ∏ i ∈ I, f i ≤ ∑ i ∈ I, e i ^ 2 := by
  classical
  induction I using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    have hin : i ∈ insert i s := Finset.mem_insert_self _ _
    have sub : s ⊆ insert i s := Finset.subset_insert _ _
    have bound := ih (fun j hj => pos j (sub hj)) (fun j hj => small j (sub hj))
      (fun j hj => loss j (sub hj))
    have step := mul_le_mul_of_nonneg_left bound (pos i hin)
    have nonneg : 0 ≤ ∑ j ∈ s, e j ^ 2 := Finset.sum_nonneg (fun j _ => sq_nonneg _)
    have cap := mul_le_mul_of_nonneg_right (small i hin) nonneg
    rw [Finset.prod_insert hi, Finset.sum_insert hi]
    linarith [loss i hin]

assert_no_sorry joint_deficit
end Spindle.Detector

namespace Spindle.Inbox

/-- Two equal-period receivers write at the same local label and
receive each other's packets at the same later local label. The
relative origin is free. F is a common increasing optical coordinate. -/
theorem two_deliveries (F : ℝ → ℝ) (mono : Monotone F) (t d L : ℝ) :
    (∃ δ : ℝ, L ≤ F (t+d+δ) - F t ∧ L ≤ F (t+d) - F (t+δ)) ↔
    L ≤ F (t+d) - F t := by
  constructor
  · rintro ⟨δ, h₁, h₂⟩
    rcases le_total δ 0 with h | h
    · exact h₁.trans (sub_le_sub (mono (show t+d+δ ≤ t+d by linarith)) le_rfl)
    · exact h₂.trans (sub_le_sub le_rfl (mono (show t ≤ t+δ by linarith)))
  · intro h
    exact ⟨0, by simpa using h, by simpa using h⟩

/-- The increasing conformal coordinate of a flat expanding slicing,
with lengths and proper times expressed in local periods. -/
noncomputable def optical (h t : ℝ) := -Real.exp (-h*t) / h

theorem de_sitter (h t d L : ℝ) (pos : 0 < h) :
    (∃ δ : ℝ, L ≤ optical h (t+d+δ) - optical h t ∧
      L ≤ optical h (t+d) - optical h (t+δ)) ↔
    L ≤ Real.exp (-h*t) * (1-Real.exp (-h*d)) / h := by
  have mono : Monotone (optical h) := by
    intro x y hxy
    apply div_le_div_of_nonneg_right _ pos.le
    apply neg_le_neg
    exact Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left hxy (neg_nonpos.mpr pos.le))
  rw [two_deliveries _ mono]
  unfold optical
  rw [mul_add, Real.exp_add, ← sub_div]
  ring_nf

assert_no_sorry two_deliveries
assert_no_sorry de_sitter
end Spindle.Inbox

namespace Spindle.Incoming

/-- A lower confidence limit for a projected electric increment implies a
lower limit on the squared mean signal. The one-sided detector error bound
is a premise. No stress, area response or gravity is inferred here. -/
theorem signal_power {n : ℕ} (w current : Fin n → ℝ)
    (reading error : ℝ)
    (calibrated : reading - ∑ i, w i * current i ≤ error)
    (positive : error ≤ reading) :
    (reading - error)^2 ≤ (∑ i, (w i)^2) * (∑ i, (current i)^2) := by
  have hp : 0 ≤ reading - error := sub_nonneg.mpr positive
  have bound : reading - error ≤ ∑ i, w i * current i := by linarith
  exact (pow_le_pow_left₀ hp bound 2).trans
    (Finset.sum_mul_sq_le_sq_mul_sq Finset.univ w current)

/-- Even choosing every tap after seeing the reports cannot evade the
projected discrepancy. The error bound must be valid for the true taps. -/
theorem lag_exclusion {n : ℕ} (B tap : Fin n → ℝ)
    (reading error gain : ℝ) (bounded : ∀ i, |tap i| ≤ gain)
    (measured : reading - ∑ i, tap i * B i ≤ error)
    (gap : gain * (∑ i, |B i|) + error < reading) : False := by
  have high : (∑ i, tap i * B i) ≤ gain * ∑ i, |B i| := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => (le_abs_self _).trans ?_
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (bounded i) (abs_nonneg _)
  linarith

assert_no_sorry signal_power
assert_no_sorry lag_exclusion

/-- Equal incoming and outgoing electric means give tail moments c-u and
c-v at successive labels. A pulse that keeps its sign has a normalized
moment between q = exp(-K) and one. The same c must meet every interval. -/
theorem common_midpoint (c u v m q : ℝ) (positive : q < 1)
    (low : q ≤ m) (high : m ≤ 1)
    (propagate : c-u = m*(v-u) + q*(c-v)) :
    |u+v-2*c| ≤ |v-u| := by
  have bound : |1+q-2*m| ≤ 1-q := abs_le.mpr ⟨by linarith, by linarith⟩
  have eq : (1-q)*(u+v-2*c) = (1+q-2*m)*(v-u) := by
    linear_combination -2 * propagate
  have hq : 0 < 1-q := by linarith
  apply le_of_mul_le_mul_left _ hq
  calc
    (1-q) * |u+v-2*c| = |(1-q)*(u+v-2*c)| := by rw [abs_mul, abs_of_pos hq]
    _ = |1+q-2*m| * |v-u| := by rw [eq, abs_mul]
    _ ≤ _ := mul_le_mul_of_nonneg_right bound (abs_nonneg _)

assert_no_sorry common_midpoint
end Spindle.Incoming

namespace Spindle.Focusing

/-- On an affine generator let F = 1 - g φ² / 6, a = F', b = F'',
v = φ', R = Ric(k,k). The balance equation here is a hypothesis. -/
theorem improved (g F a b v R : ℝ) (hg : 0 ≤ g) (hF : 0 < F) (small : F ≤ 1)
    (balance : F * R = g * v^2 + b) :
    g*v^2 + (b/F - (a/F)^2) ≤ R := by
  have h : g*v^2 ≤ g*v^2/F :=
    (le_div_iff₀ hF).mpr (mul_le_of_le_one_right (by positivity) small)
  have hR : R = (g*v^2 + b)/F := (eq_div_iff hF.ne').mpr (by rw [mul_comm, balance])
  rw [hR, add_div]
  linarith [sq_nonneg (a/F)]

/-- Optical expansion plus the logarithmic derivative of F is B.
Use a mean slope test to avoid postulating a constant stress between
the two cuts. The correction must vanish at the two endpoints to
read the result as a drop of optical expansion itself. -/
theorem beam_drop (g a b : ℝ) (hg : 0 ≤ g) (hab : a < b)
    (B dB φ v : ℝ → ℝ)
    (hb : ∀ t ∈ Set.Icc a b, HasDerivAt B (dB t) t)
    (hp : ∀ t ∈ Set.Icc a b, HasDerivAt φ (v t) t)
    (ray : ∀ t ∈ Set.Ioo a b, dB t ≤ -(g*(v t)^2)) :
    g*(φ b - φ a)^2/(b-a) ≤ B a - B b := by
  let c := (φ b - φ a)/(b-a)
  let f := fun t => B t + (2*g*c) * φ t
  let d := fun t => dB t + (2*g*c) * v t
  have hd : ∀ t ∈ Set.Icc a b, HasDerivAt f (d t) t := by
    intro t ht
    exact (hb t ht).add ((hp t ht).const_mul _)
  have hfc : ContinuousOn f (Set.Icc a b) :=
    fun t ht => (hd t ht).continuousAt.continuousWithinAt
  obtain ⟨t,ht,hs⟩ := exists_hasDerivAt_eq_slope f d hab hfc
    (fun t ht => hd t (Set.Ioo_subset_Icc_self ht))
  have high : d t ≤ g*c^2 := by
    unfold d
    nlinarith [ray t ht, mul_nonneg hg (sq_nonneg (v t - c))]
  rw [hs] at high
  have len : 0 < b-a := sub_pos.mpr hab
  have bound := (div_le_iff₀ len).mp high
  have hc : c * (b-a) = φ b - φ a := div_mul_cancel₀ _ len.ne'
  unfold f at bound
  apply (div_le_iff₀ len).mpr
  nlinarith only [mul_le_mul_of_nonneg_right bound len.le, congrArg (fun z => g*z^2) (sub_eq_zero.mpr hc)]

assert_no_sorry improved
assert_no_sorry beam_drop
end Spindle.Focusing

namespace Spindle.Overlap

/-- Complete the square for a Gaussian electrical difference with
variance six times the exponential weight of the survey reader. -/
theorem complete_square (I D b : ℝ) :
    (D-I)^2 + b^2*D^2 = (1+b^2)*(D-I/(1+b^2))^2 + I^2*b^2/(1+b^2) := by
  have h : 0 < 1+b^2 := by positivity
  field_simp
  ring

/-- Along a survey ray let u be squared displacement. The derivative
of the measured affinity with respect to u gives half its second
derivative with respect to displacement at the centre. -/
theorem central_rate (I b : ℝ) :
    HasDerivAt (fun u : ℝ => Real.exp (-(I^2/12)*(b^2*u)/(1+b^2*u)))
      (-(I^2/6)*b^2/2) 0 := by
  have d := (hasDerivAt_id' (0 : ℝ)).const_mul (b^2)
  have h := ((d.const_mul (-(I^2/12))).div (d.const_add 1) (by norm_num)).exp
  convert h using 1
  simp
  ring

/-- Three separately surveyed contacts. Their signed mean increments
sum to the recorded load change, irrespective of the loop forces. -/
theorem recorded_change (a b c q : ℝ) (gauss : a+b+c=q) :
    q^2/18 ≤ a^2/6+b^2/6+c^2/6 := by
  subst q
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (c-a)]

/-- The largest incident contact has magnitude at least one third when
the home has a nonzero integer change. If the neighbour does not
cancel that change, at least one remaining contact at these two homes
has magnitude at least one quarter. -/
theorem shared_pair (a b c d e : ℝ) (change : 1 ≤ |a+b+c|)
    (largest : |b| ≤ |a| ∧ |c| ≤ |a|)
    (mismatch : 1 ≤ |(a+b+c)+(-a+d+e)|) :
    1/3 ≤ |a| ∧ (1/4 ≤ |b| ∨ 1/4 ≤ |c| ∨ 1/4 ≤ |d| ∨ 1/4 ≤ |e|) := by
  constructor
  · linarith [abs_add_le a b, abs_add_le (a+b) c, largest.1, largest.2]
  · rw [show a+b+c+(-a+d+e) = b+c+(d+e) by ring] at mismatch
    by_contra! h
    linarith [abs_add_le b c, abs_add_le d e, abs_add_le (b+c) (d+e)]

/-- Rest-component correction from keeping the information of
non-admission. The cosines are the three pairwise bearing products. -/
theorem joint_correction (a b c x y z : ℝ) :
    (a+b+c)^2 - (a^2+b^2+c^2+2*a*b*x^2+2*b*c*y^2+2*c*a*z^2) =
      2*(a*b*(1-x^2)+b*c*(1-y^2)+c*a*(1-z^2)) := by ring

assert_no_sorry complete_square
assert_no_sorry central_rate
assert_no_sorry recorded_change
assert_no_sorry shared_pair
assert_no_sorry joint_correction
end Spindle.Overlap

namespace Spindle.Launch

/-- When conditional word weights are unchanged after seeing the local
answers, even an imperfect positive prediction has unit mean ratio. -/
theorem mixture {ι : Type*} (I : Finset ι) (w L : ι → ℝ)
    (pos : 0 < ∑ i ∈ I, w i * L i) :
    ∑ i ∈ I, w i * (L i / ∑ j ∈ I, w j * L j) = 1 := by
  simp_rw [← mul_div_assoc]
  rw [← Finset.sum_div, div_self pos.ne']

/-- Bound the total conditional weight of every word passing a fixed cut. -/
theorem tail {ι : Type*} (I J : Finset ι) (sub : J ⊆ I) (w e : ι → ℝ) (k : ℝ)
    (nonneg : ∀ i ∈ I, 0 ≤ w i) (ratio : ∀ i ∈ I, 0 ≤ e i)
    (mean : ∑ i ∈ I, w i * e i = 1) (cut : ∀ i ∈ J, k ≤ e i) :
    (∑ i ∈ J, w i) * k ≤ 1 := by
  rw [Finset.sum_mul]
  calc
    _ ≤ ∑ i ∈ J, w i * e i := Finset.sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (cut i hi) (nonneg i (sub hi))
    _ ≤ ∑ i ∈ I, w i * e i := Finset.sum_le_sum_of_subset_of_nonneg sub
      (fun i hi _ => mul_nonneg (nonneg i hi) (ratio i hi))
    _ = 1 := mean

/-- In two adjacent angle directions the survey has a cross term.
A diagonal detector cannot be its positive scalar multiple. -/
theorem diagonal {a b c r : ℝ} (cross : c ≠ 0) (pos : 0 < r)
    (same : a + b = r * (2 + 2*c)) (opposite : a + b = r * (2 - 2*c)) :
    False := by
  have h : r * c = 0 := by linarith
  exact (mul_ne_zero pos.ne' cross) h

/-- Physical distance at emission, expressed in periods, must be
inside one Hubble radius if a light signal arrives in finite time. -/
theorem reachable {r h t : ℝ} (expanding : 0 < h)
    (ray : r ≤ (1 - Real.exp (-h*t)) / h) : r * h < 1 := by
  have bound := (le_div_iff₀ expanding).mp ray
  linarith [Real.exp_pos (-h*t)]

assert_no_sorry mixture
assert_no_sorry tail
assert_no_sorry diagonal
assert_no_sorry reachable
end Spindle.Launch

namespace Spindle.Exchange

/-- The relay epoch drops out of a round trip inequality. Only the
order of reception and later transmission at the relay is needed. -/
theorem budget {a b c d r : ℝ} (outward : r ≤ b-a)
    (respond : b ≤ c) (inward : r ≤ d-c) : 2*r ≤ d-a := by
  linarith

noncomputable def ratio (b c : ℝ) : ℝ := (b+c)/(1+b*c)

/-- Equal comoving distances for two direct rays emitted at different
local dates. b is exp(-H times the emission gap), c the lag factor. -/
theorem reciprocal {u v b c : ℝ} (hb : 0 < b) (hc : 0 < c)
    (rays : u-v*c = b*(v-u*c)) :
    u = ratio b c * v := by
  unfold ratio
  have h : 0 < 1+b*c := by positivity
  field_simp
  linarith

theorem strict {b c d : ℝ} (p : 0 < b) (q : b < 1)
    (u : 0 < c) (v : c < d) : ratio b c < ratio b d := by
  have w : 0 < d := u.trans v
  unfold ratio
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have h : 0 < (1-b)*(1+b)*(d-c) :=
    mul_pos (mul_pos (by linarith) (by positivity)) (by linarith)
  linarith

/-- A triangle of three exchanges cannot close the inferred epoch ratios
when the first two lags match and the third is at least as long. -/
theorem cycle {a b c d : ℝ} (pa : 0 < a) (qa : a < 1)
    (pb : 0 < b) (qb : b < 1) (pc : 0 < c) (qc : c < 1)
    (pd : 0 < d) (le : d ≤ c) :
    ratio a c * ratio b d < ratio (a*b) c := by
  have m : ratio b d ≤ ratio b c := by
    rcases le.eq_or_lt with rfl | h
    · exact le_rfl
    · exact (strict pb qb pd h).le
  apply lt_of_le_of_lt (mul_le_mul_of_nonneg_left m
    (show 0 ≤ ratio a c by unfold ratio; positivity))
  unfold ratio
  rw [div_mul_div_comm, div_lt_div_iff₀ (by positivity) (by positivity)]
  have h : 0 < c*(1-a)*(1-b)*(1-c)*(1-a*b) := by
    have h₁ : 0 < 1-a := by linarith
    have h₂ : 0 < 1-b := by linarith
    have h₃ : 0 < 1-c := by linarith
    have h₄ : 0 < 1-a*b := by nlinarith
    positivity
  linarith

assert_no_sorry budget
assert_no_sorry reciprocal
assert_no_sorry strict
assert_no_sorry cycle
end Spindle.Exchange

namespace Spindle.Exchange

/-- A static relay has low angle theta / cosh(s * theta), where
s = 2 pi times its optical distance in periods divided by log 3.
The bound holds even for an arbitrarily fast central hand. -/
theorem relay_limit (theta s : ℝ) (pos : 0 < s) :
    theta / Real.cosh (s * theta) ≤ 2 / (Real.exp 1 * s) := by
  have h := Real.add_one_le_exp (s*theta-1)
  have h' : s*theta ≤ Real.exp (s*theta) / Real.exp 1 := by
    rw [← Real.exp_sub]
    linarith
  have h'' := (le_div_iff₀ (Real.exp_pos 1)).mp h'
  rw [div_le_div_iff₀ (Real.cosh_pos _) (mul_pos (Real.exp_pos 1) pos),
    Real.cosh_eq]
  linarith [Real.exp_pos (-(s*theta))]

assert_no_sorry relay_limit
end Spindle.Exchange

namespace Spindle.Spread

/-- Log distances at emission. The sign condition on the change of rate
works in either direction, including a faster contraction. The response
may be different at every lag and on every settlement. -/
theorem ordered (di dj ki kj g h : ℝ) (f : ℝ → ℝ) (decreases : Antitone f)
    (bound : di + g * ki ≤ dj + g * kj)
    (faster : 0 ≤ (h - g) * (kj - ki)) :
    f (dj + h * kj) ≤ f (di + h * ki) := by
  apply decreases
  linarith

/-- If each conditional mean may depart from the ordered curve by e,
the paired contrast can have mean at most 2e for unit total weight. -/
theorem weighted {ι : Type} (s : Finset ι) (a b c d w : ι → ℝ) (e : ℝ)
    (pos : ∀ i ∈ s, 0 ≤ w i) (normalized : ∑ i ∈ s, w i = 1)
    (order : ∀ i ∈ s, d i ≤ c i)
    (lower : ∀ i ∈ s, c i - e ≤ a i) (upper : ∀ i ∈ s, b i ≤ d i + e) :
    ∑ i ∈ s, w i * (b i - a i) ≤ 2 * e := by
  calc
    _ ≤ ∑ i ∈ s, w i * (2 * e) := by
      apply Finset.sum_le_sum
      intro i hi
      apply mul_le_mul_of_nonneg_left _ (pos i hi)
      linarith [lower i hi, upper i hi, order i hi]
    _ = 2 * e := by rw [← Finset.sum_mul, normalized, one_mul]

assert_no_sorry ordered
assert_no_sorry weighted
end Spindle.Spread

namespace Spindle.TwoCentres

/-- A fixed time translation per question cannot reverse both strict
information orders. No relation between the two local clocks is used. -/
theorem reversal (f g : ℝ → ℝ) (hf : Monotone f) (hg : Monotone g)
    (a b a' b' d e : ℝ)
    (x : f (b - d) < f a) (y : g a < g (b - e))
    (z : f a' < f (b' - d)) (w : g (b' - e) < g a') : False := by
  have h₁ := lt_of_not_ge (fun h : a ≤ b - d => (not_le_of_gt x) (hf h))
  have h₂ := lt_of_not_ge (fun h : b - e ≤ a => (not_le_of_gt y) (hg h))
  have h₃ := lt_of_not_ge (fun h : b' - d ≤ a' => (not_le_of_gt z) (hf h))
  have h₄ := lt_of_not_ge (fun h : a' ≤ b' - e => (not_le_of_gt w) (hg h))
  linarith

/-- A common cumulative reading has to fit both budgets. At every
later pair the increase of the smaller budget fits both remainders. -/
theorem common (a b c d : ℝ) (ha : a ≤ c) (hb : b ≤ d) :
    0 ≤ min c d - min a b ∧
    min c d - min a b ≤ (a - min a b) + (c - a) ∧
    min c d - min a b ≤ (b - min a b) + (d - b) ∧
    (∀ r : ℝ, r ≤ c → r ≤ d → r ≤ min c d) := by
  refine ⟨sub_nonneg.mpr (min_le_min ha hb), ?_, ?_, fun _ x y => le_min x y⟩
  · linarith [min_le_left c d]
  · linarith [min_le_right c d]

/-- Split a signal of squared mean p between an output and a retained
coordinate using an orthogonal pair and a fresh unit of detector noise. -/
theorem split (p q : ℝ) (hq : 0 ≤ q) (hp : q ≤ p) :
    ∃ c s : ℝ, c^2 + s^2 = 1 ∧ c*s + s*(-c) = 0 ∧
      c^2 * p = q ∧ s^2 * p = p-q := by
  by_cases h : p = 0
  · have h' : q = 0 := by linarith
    exact ⟨1, 0, by norm_num [h, h']⟩
  have pos : 0 < p := lt_of_le_of_ne (le_trans hq hp) (Ne.symm h)
  refine ⟨Real.sqrt (q / p), Real.sqrt ((p-q) / p), ?_⟩
  rw [Real.sq_sqrt (div_nonneg hq pos.le),
      Real.sq_sqrt (div_nonneg (sub_nonneg.mpr hp) pos.le)]
  refine ⟨?_, by ring, div_mul_cancel₀ _ h, div_mul_cancel₀ _ h⟩
  rw [← add_div, add_sub_cancel, div_self h]

assert_no_sorry reversal
assert_no_sorry common
assert_no_sorry split

/-- A change of interpolation weights on the same earlier readings.
The pointwise bounds can allow a different detector at every write. -/
theorem drift_bound {ι : Type} (s : Finset ι) (w v f m : ι → ℝ)
    (h : ∀ i ∈ s, |f i| ≤ m i) :
    |(∑ i ∈ s, w i * f i) - ∑ i ∈ s, v i * f i| ≤
      ∑ i ∈ s, |w i - v i| * m i := by
  rw [← Finset.sum_sub_distrib]
  refine le_trans (Finset.abs_sum_le_sum_abs _ _) (Finset.sum_le_sum ?_)
  intro i hi
  rw [← sub_mul, abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

/-- For shifts within the same pair of adjacent dates, alternating
signs attain the triangle bound. Swapping both signs gives the same
absolute value. -/
theorem alternating (a b u v : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |((1-u)*a + u*(-b)) - ((1-v)*a + v*(-b))| = |v-u| * (a+b) := by
  rw [show (1-u)*a + u*(-b) - ((1-v)*a + v*(-b)) = (v-u)*(a+b) by ring,
      abs_mul, abs_of_nonneg (add_nonneg ha hb)]

assert_no_sorry drift_bound
assert_no_sorry alternating
end Spindle.TwoCentres
