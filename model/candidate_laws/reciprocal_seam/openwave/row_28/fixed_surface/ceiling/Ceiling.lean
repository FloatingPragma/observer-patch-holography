import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Topology.Order.OrderClosed
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Scalar sign test for the area of a totally geodesic spherical cut.
A is its proper area, Q its second derivative under unit parallel
displacement, I the integral of the squared tangential gradient of
log lapse in the interior. H means that the cut is the whole horizon.
If H fails the geometric application must put the entire cut inside.

The Jacobi identity, interior lapse identity, continuation in the
equality case and horizon rigidity are explicit inputs. These results
neither prove the geometric hypotheses nor identify a physical area
reader. In particular horizon rigidity is used only after proving H.
-/
namespace ReciprocalSeam.FixedSurface.Ceiling
open Filter
open scoped Topology
set_option autoImplicit false

variable {A Q I Λ : ℝ} {H P : Prop}

/-- Interior cuts are on the small-area side of the gap. -/
theorem interior (jacobi : Q = 4*Real.pi - Λ*A)
    (lapse : ¬H → Q = I ∧ 0 ≤ I) (inside : ¬H) :
    0 ≤ Q ∧ Λ*A/(12*Real.pi) ≤ 1/3 := by
  obtain ⟨e, pos⟩ := lapse inside
  refine ⟨e.symm ▸ pos, ?_⟩
  apply (div_le_iff₀ (show 0 < 12*Real.pi by linarith [Real.pi_pos])).mpr
  linarith

/-- A strict decrease at second order needs no equality-case theorem. -/
theorem negative (jacobi : Q = 4*Real.pi - Λ*A)
    (lapse : ¬H → Q = I ∧ 0 ≤ I)
    (rigidity : H → 4*Real.pi ≤ Λ*A → Λ*A = 12*Real.pi)
    (sign : Q < 0) : H ∧ Λ*A = 12*Real.pi ∧ Q = -8*Real.pi := by
  have hor : H := by
    by_contra inside
    exact (not_lt_of_ge (interior jacobi lapse inside).1) sign
  have area := rigidity hor (by linarith)
  exact ⟨hor, area, by linarith⟩

/-- P denotes the exceptional parallel continuation in the interior.
At Q = 0 the horizon hypothesis would contradict rigidity, while an
interior sphere would require precisely this continuation. -/
theorem flatRequiresContinuation (jacobi : Q = 4*Real.pi - Λ*A)
    (lapse : ¬H → Q = I ∧ 0 ≤ I)
    (rigidity : H → 4*Real.pi ≤ Λ*A → Λ*A = 12*Real.pi)
    (extend : ¬H → I = 0 → P) (flat : Q = 0) : ¬H ∧ P := by
  have inside : ¬H := by
    intro hor
    have area := rigidity hor (by linarith)
    linarith [Real.pi_pos]
  exact ⟨inside, extend inside ((lapse inside).1.symm.trans flat)⟩

/-- With the continuation excluded even a weak ceiling suffices. -/
theorem nonpositive (jacobi : Q = 4*Real.pi - Λ*A)
    (lapse : ¬H → Q = I ∧ 0 ≤ I)
    (rigidity : H → 4*Real.pi ≤ Λ*A → Λ*A = 12*Real.pi)
    (extend : ¬H → I = 0 → P) (excluded : ¬P) (sign : Q ≤ 0) :
    H ∧ Λ*A = 12*Real.pi ∧ Q = -8*Real.pi := by
  apply negative jacobi lapse rigidity
  exact lt_of_le_of_ne sign fun flat =>
    excluded (flatRequiresContinuation jacobi lapse rigidity extend flat).2

/-- In normalized units no reading lies between the two branches.
The equality endpoint at 1/3 still needs the continuation check. -/
theorem normalizedGap (jacobi : Q = 4*Real.pi - Λ*A)
    (lapse : ¬H → Q = I ∧ 0 ≤ I)
    (rigidity : H → 4*Real.pi ≤ Λ*A → Λ*A = 12*Real.pi) :
    (Λ*A/(12*Real.pi) ≤ 1/3 ∧ 0 ≤ Q/(4*Real.pi)) ∨
    (H ∧ Λ*A/(12*Real.pi) = 1 ∧ Q/(4*Real.pi) = -2) := by
  have a : 0 < 12*Real.pi := by linarith [Real.pi_pos]
  have b : 0 < 4*Real.pi := by linarith [Real.pi_pos]
  rcases lt_or_ge Q 0 with neg | pos
  · obtain ⟨hor, area, q⟩ := negative jacobi lapse rigidity neg
    right
    exact ⟨hor, (div_eq_iff a.ne').mpr (by linarith), (div_eq_iff b.ne').mpr (by linarith)⟩
  · left
    exact ⟨(div_le_iff₀ a).mpr (by linarith), div_nonneg pos b.le⟩

/-- A positive quadratic calibration at a stationary cut and even
just a sequence of non-increasing counts accumulating from one side
force Q ≤ 0. A fixed finite list at steps bounded away from zero does
not give this premise. The gain includes squared displacement speed. -/
theorem countCeiling {C : ℝ → ℝ} {g : ℝ} (gain : 0 < g)
    (calibration : Tendsto (fun t => 2 * (C t - C 0) / t^2)
      (𝓝[>] (0 : ℝ)) (𝓝 (g*Q)))
    (ceiling : ∃ᶠ t in 𝓝[>] (0 : ℝ), C t ≤ C 0) : Q ≤ 0 := by
  have s : g*Q ≤ 0 := le_of_tendsto_of_frequently calibration
    (ceiling.mono fun t h => div_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonneg_of_nonpos (by norm_num) (sub_nonpos.mpr h)) (sq_nonneg t))
  exact le_of_mul_le_mul_left (by rw [mul_zero]; exact s) gain

/-- A positive finite cosine spectrum is bounded above by its zero
reading. The constant term is arbitrary. -/
theorem cosineCeiling {ι : Type*} (s : Finset ι) (weight freq : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ weight i) (t : ℝ) :
    ∑ i ∈ s, weight i * Real.cos (freq i * t) ≤ ∑ i ∈ s, weight i := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_of_le_one_right (pos i hi) (Real.cos_le_one _)

/-- For a calibrated second moment, a single nonconstant positive
component forces the strict sign, regardless of unknown positive gain. -/
theorem cosineStrict {ι : Type*} (s : Finset ι) (weight freq : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ weight i) {g : ℝ} (gain : 0 < g)
    (moment : g*Q = -∑ i ∈ s, weight i * (freq i)^2)
    (j : ι) (seen : j ∈ s) (amp : 0 < weight j) (moving : freq j ≠ 0) :
    Q < 0 := by
  have one : weight j * (freq j)^2 ≤ ∑ i ∈ s, weight i * (freq i)^2 :=
    Finset.single_le_sum (f := fun i => weight i * (freq i)^2)
      (fun i hi => mul_nonneg (pos i hi) (sq_nonneg _)) seen
  have nz := mul_pos amp (sq_pos_of_ne_zero moving)
  by_contra! bad
  linarith [mul_nonneg gain.le bad]

/-- For an arbitrary positive cosine spectrum the loss at two steps
is at most four times the loss at one. No frequency bound is needed. -/
theorem cosineDoubling {ι : Type*} (s : Finset ι) (weight freq : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ weight i) (t : ℝ) :
    ∑ i ∈ s, weight i * (1 - Real.cos (freq i * (2*t))) ≤
      4 * ∑ i ∈ s, weight i * (1 - Real.cos (freq i * t)) := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_left_comm (freq i), Real.cos_two_mul, mul_left_comm (4 : ℝ)]
  apply mul_le_mul_of_nonneg_left _ (pos i hi)
  nlinarith [sq_nonneg (1 - Real.cos (freq i * t))]

/-- One finite observed drop suffices with a proved doubling inequality
down to arbitrarily short displacements. Constancy on a finite sampling
grid would not imply constancy between the samples. -/
theorem oneDrop {C : ℝ → ℝ} {g T : ℝ} (gain : 0 < g)
    (calibration : Tendsto (fun t => 2 * (C t - C 0) / t^2)
      (𝓝[>] (0 : ℝ)) (𝓝 (g*Q)))
    (doubling : ∀ t : ℝ, 0 < t → C 0 - C (2*t) ≤ 4*(C 0 - C t))
    (time : 0 < T) (drop : C T < C 0) :
    g*Q ≤ 2 * (C T - C 0) / T^2 ∧ Q < 0 := by
  let t (n : ℕ) := T / 2^n
  have pos (n : ℕ) : 0 < t n := div_pos time (pow_pos (by norm_num) n)
  have limit : Tendsto t atTop (𝓝[>] (0 : ℝ)) :=
    tendsto_nhdsWithin_iff.mpr
      ⟨tendsto_const_nhds.div_atTop (tendsto_pow_atTop_atTop_of_one_lt one_lt_two),
        Eventually.of_forall pos⟩
  let d (x : ℝ) := 2*(C x - C 0) / x^2
  have bound (n : ℕ) : d (t n) ≤ d T := by
    induction n with
    | zero =>
      change d (T / 2^(0 : ℕ)) ≤ d T
      rw [pow_zero, div_one]
    | succ n ih =>
      apply le_trans _ ih
      have e : t n = 2 * t (n+1) := by
        unfold t
        rw [pow_succ]
        field_simp
      conv_rhs => rw [e]
      have p := pos (n+1)
      have h := doubling (t (n+1)) p
      unfold d
      field_simp
      linarith
  have b : g*Q ≤ d T := le_of_tendsto' (calibration.comp limit) bound
  have neg : d T < 0 := div_neg_of_neg_of_pos
    (mul_neg_of_pos_of_neg (by norm_num) (sub_neg.mpr drop)) (sq_pos_of_pos time)
  exact ⟨b, lt_of_mul_lt_mul_left (by rw [mul_zero]; exact b.trans_lt neg) gain.le⟩

assert_no_sorry cosineDoubling
assert_no_sorry oneDrop
assert_no_sorry interior
assert_no_sorry negative
assert_no_sorry flatRequiresContinuation
assert_no_sorry nonpositive
assert_no_sorry normalizedGap
assert_no_sorry countCeiling
assert_no_sorry cosineCeiling
assert_no_sorry cosineStrict
end ReciprocalSeam.FixedSurface.Ceiling
