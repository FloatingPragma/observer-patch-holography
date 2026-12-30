import Thermodynamics.EinsteinPremiseLink

/-! Finite consequences of the two independent lookups on the eight supported
door pairs. The signed paths identify a modular price shared by several door
pairs. All entropy and relative entropy below are on the original pairs. -/

namespace OPH.RecordedFirstLaw
open OPH.Thermodynamics

inductive Level | seven | ten | three | two

def numerator : Level → ℝ
  | .seven => 7 | .ten => 10 | .three => 3 | .two => 2

def signature : Level → ℝ × ℝ × ℝ
  | .seven => (0,0,0) | .ten => (1,0,0)
  | .three => (1,1,0) | .two => (1,0,1)

noncomputable def pathCost (s : ℝ × ℝ × ℝ) : ℝ :=
  Real.log (36/7) + s.1 * Real.log (7/10) + s.2.1 * Real.log (10/3) +
    s.2.2 * Real.log 5

private theorem cost_lookup (l : Level) :
    pathCost (signature l) = -Real.log (numerator l / 36) := by
  have join (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
      Real.log (36/a) + Real.log (a/b) = Real.log (36/b) := by
    rw [← Real.log_mul (by positivity) (by positivity)]
    congr 1
    field_simp
  rw [← Real.log_inv, inv_div]
  cases l <;> simp only [pathCost, signature, numerator, zero_mul, one_mul, add_zero]
  · exact join 7 10 (by norm_num) (by norm_num)
  · rw [join 7 10 (by norm_num) (by norm_num), join 10 3 (by norm_num) (by norm_num)]
  · rw [join 7 10 (by norm_num) (by norm_num)]
    convert join 10 2 (by norm_num) (by norm_num) using 2
    norm_num

/-- The two lookups are checked separately against the marked journals. -/
structure Survey (Ω : Type*) where
  level : Ω → Level
  reference : Ω → ℝ
  paths : Ω → ℝ × ℝ × ℝ
  counts : ∀ x, reference x = numerator (level x) / 36
  directed : ∀ x, paths x = signature (level x)

namespace Survey

variable {Ω : Type*} (s : Survey Ω)

theorem price (x : Ω) : pathCost (s.paths x) = -Real.log (s.reference x) := by
  rw [s.directed, s.counts, cost_lookup]

theorem faithful (x : Ω) : 0 < s.reference x := by
  rw [s.counts]
  cases s.level x <;> norm_num [numerator]

variable [Fintype Ω]

/-- The first Einstein-branch functional equality evaluated on an arbitrary
mass-preserving variation. Its value uses only the three directed readings. -/
theorem tangent (d : MassZero Ω) :
    pairing Ω (fun x => -(1 + Real.log (s.reference x))) d =
      pairing Ω (fun x => pathCost (s.paths x)) d := by
  simp only [price]
  have h := (thermoFirstLawData_passes s.reference (fun _ => 0)
    (fun x => -Real.log (s.reference x)) (fun _ => by ring)).1
  exact congrArg (fun f : MassZero Ω →ₗ[ℝ] ℝ => f d) h

variable [DecidableEq Ω]

theorem exact_remainder (p : Ω → ℝ) :
    shannon p - shannon s.reference =
      pairing Ω (fun x => pathCost (s.paths x)) (fun x => p x - s.reference x) -
        kl p s.reference := by
  simpa only [price] using shannon_diff_eq_pairing_sub_kl p s.reference s.faithful

/-- Any nonnegative same-mass reading with the same mean directed price
has entropy at most the reference entropy. This constraint is statistical. -/
theorem fixed_price_ceiling (p : Ω → ℝ) (hp : ∀ x, 0 ≤ p x)
    (mass : ∑ x, p x = ∑ x, s.reference x)
    (fixed : pairing Ω (fun x => pathCost (s.paths x)) (fun x => p x - s.reference x) = 0) :
    shannon p ≤ shannon s.reference := by
  have nonneg := kl_nonneg p s.reference hp (fun x => (s.faithful x).le)
    (fun x h => absurd h (ne_of_gt (s.faithful x))) mass
  linarith [s.exact_remainder p]

/-- The experimental exchanges have full support. At fixed price a changed
full-support law has strictly lower entropy than the reference. -/
theorem strict_ceiling (p : Ω → ℝ) (hp : ∀ x, 0 < p x)
    (mass : ∑ x, p x = ∑ x, s.reference x) (different : p ≠ s.reference)
    (fixed : pairing Ω (fun x => pathCost (s.paths x)) (fun x => p x - s.reference x) = 0) :
    shannon p < shannon s.reference := by
  have positive := kl_pos_of_ne p s.reference hp s.faithful mass different
  linarith [s.exact_remainder p]

end Survey

/-- This comparison also covers the unbalanced source mixture. Its own two
exchanged cells start equally populated, even though other cells have moved
relative to the balanced reference. -/
theorem exchange_drops_entropy {Ω : Type*} [Fintype Ω] [DecidableEq Ω]
    (p q : Ω → ℝ) (a b : Ω) (t : ℝ) (peq : p a = p b)
    (hp : ∀ x, 0 < p x) (hq : ∀ x, 0 < q x) (changed : q ≠ p)
    (move : ∀ x, q x - p x = (if x = b then t else 0) - (if x = a then t else 0)) :
    shannon q < shannon p := by
  have mass : ∑ x, q x = ∑ x, p x := by
    apply sub_eq_zero.mp
    rw [← Finset.sum_sub_distrib]
    simp [move, Finset.sum_sub_distrib]
  have cost : pairing Ω (fun x => -Real.log (p x)) (fun x => q x - p x) = 0 := by
    simp [pairing_apply, move, sub_mul, ite_mul, Finset.sum_sub_distrib, peq]
  have positive := kl_pos_of_ne q p hq hp mass changed
  linarith [shannon_diff_eq_pairing_sub_kl q p hp]

end OPH.RecordedFirstLaw
