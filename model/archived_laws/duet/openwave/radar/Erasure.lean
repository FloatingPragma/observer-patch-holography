import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Data.Int.Interval
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Duet erasure and a saturated clock ratio

The two face gains must share the same background. Move and hold
must use the same pre-choice weights. These are exact probability
statements on finite admitted support, with no bound on the increments.
-/

namespace OPH.Duet.Erasure

open Real

variable {W : ℝ → ℝ} {C u v β s z : ℝ}

/-- The common contribution C is measured in work units. Only the
shared edge depends on the sign of the residual u. -/
noncomputable def gain (W : ℝ → ℝ) (C u : ℝ) :=
  max 0 (C + W |u| - W |1 + u|)

private theorem unclipped {x : ℝ} (h : 0 < max 0 x) : max 0 x = x := by
  rcases le_total 0 x with p | p
  · exact max_eq_right p
  · rw [max_eq_left p] at h
    exact (lt_irrefl _ h).elim

/-- Equal silence is insufficient. Equal positive credits force the
shared edge to have cleared, for any strictly increasing magnitude cost. -/
theorem erasure (inc : StrictMonoOn W (Set.Ici 0))
    (paid : 0 < gain W C u) (matched : gain W C u = gain W C (-u)) :
    u = 0 := by
  have other := paid.trans_eq matched
  unfold gain at *
  rw [unclipped paid, unclipped other, abs_neg] at matched
  have eq : W |1 + u| = W |1 + -u| := by linarith
  have e := inc.injOn (abs_nonneg (1 + u)) (abs_nonneg (1 + -u)) eq
  have squares := congrArg (fun x : ℝ => x ^ 2) e
  dsimp only at squares
  rw [sq_abs, sq_abs] at squares
  linarith

theorem unit_writer (inc : StrictMonoOn W (Set.Ici 0))
    (paid : 0 < gain W C (v - 1))
    (matched : gain W C (v - 1) = gain W C (-(v - 1))) : v = 1 :=
  sub_eq_zero.mp (erasure inc paid matched)

/-- Neutral erasure pays the cost difference on five unit edges.
The clock gives their common log scale per edge. -/
theorem calibration {r : ℝ}
    (neutral : r = exp (-5 * β * (W 1 - W 0))) :
    -log r / 5 = β * (W 1 - W 0) := by
  rw [neutral, log_exp]
  ring

/-- A unit writing of orientation s leaves residual magnitude |z-s|
after the probe. The common incoming clock factor cancels on this axis. -/
theorem axial {r A : ℝ} (inc : StrictMonoOn W (Set.Ici 0)) (price : 0 < β)
    (scale : A = β * (W 1 - W 0)) (unit : |s| = 1)
    (response : r = exp (β * (W |z - s| - W |s|) / 2)) :
    exp (-A / 2) ≤ r ∧ (r = exp (-A / 2) ↔ z = s) := by
  have origin : (0 : ℝ) ∈ Set.Ici (0 : ℝ) := Set.mem_Ici.mpr le_rfl
  have low : W 0 ≤ W |z - s| :=
    (inc.le_iff_le origin (abs_nonneg (z - s))).mpr (abs_nonneg _)
  rw [response, unit, scale]
  constructor
  · exact exp_le_exp.mpr (by linarith [mul_le_mul_of_nonneg_left low price.le])
  constructor
  · intro h
    have zero : β * (W |z - s| - W 0) = 0 := by linarith [exp_injective h]
    have eq := sub_eq_zero.mp ((mul_eq_zero.mp zero).resolve_left price.ne')
    exact sub_eq_zero.mp (abs_eq_zero.mp (inc.injOn (abs_nonneg (z - s)) origin eq))
  · intro h
    rw [h, sub_self, abs_zero]
    congr 1
    ring

/-- A component can have zero weight. The ratio identifies the
increment exactly on the positive support of the matched comparison. -/
theorem mixture {ι : Type*} (S : Finset ι) (w m h z : ι → ℝ) {L : ℝ}
    (weights : ∀ i ∈ S, 0 ≤ w i)
    (active : ∃ i ∈ S, 0 < w i)
    (holds : ∀ i ∈ S, 0 < h i)
    (cases : ∀ i ∈ S, 0 < w i →
      L ≤ m i / h i ∧ (m i / h i = L ↔ z i = s)) :
    L ≤ (∑ i ∈ S, w i * m i) / (∑ i ∈ S, w i * h i) ∧
    ((∑ i ∈ S, w i * m i) / (∑ i ∈ S, w i * h i) = L ↔
      ∀ i ∈ S, 0 < w i → z i = s) := by
  obtain ⟨j, hj, wj⟩ := active
  have pos : 0 < ∑ i ∈ S, w i * h i :=
    Finset.sum_pos' (fun i hi => mul_nonneg (weights i hi) (holds i hi).le)
      ⟨j, hj, mul_pos wj (holds j hj)⟩
  have nn (i : ι) (hi : i ∈ S) : 0 ≤ w i * (m i - L * h i) := by
    rcases (weights i hi).eq_or_lt with hw | hw
    · rw [← hw, zero_mul]
    exact mul_nonneg hw.le (sub_nonneg.mpr ((le_div_iff₀ (holds i hi)).mp (cases i hi hw).1))
  have gap : (∑ i ∈ S, w i * m i) - L * (∑ i ∈ S, w i * h i) =
      ∑ i ∈ S, w i * (m i - L * h i) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  constructor
  · rw [le_div_iff₀ pos, ← sub_nonneg, gap]
    exact Finset.sum_nonneg nn
  rw [div_eq_iff pos.ne', ← sub_eq_zero, gap, Finset.sum_eq_zero_iff_of_nonneg nn]
  constructor
  · intro zero i hi hw
    have e := (mul_eq_zero.mp (zero i hi)).resolve_left hw.ne'
    exact (cases i hi hw).2.mp ((div_eq_iff (holds i hi).ne').mpr (sub_eq_zero.mp e))
  · intro hit i hi
    rcases (weights i hi).eq_or_lt with hw | hw
    · rw [← hw, zero_mul]
    have e := (cases i hi hw).2.mpr (hit i hi hw)
    rw [(div_eq_iff (holds i hi).ne').mp e, sub_self, mul_zero]

/-- The neutral ratio fixes the threshold. Exact saturation then
identifies every admitted increment without assuming discrete charges. -/
theorem saturated {ι : Type*} (S : Finset ι) (w m h z : ι → ℝ) {r : ℝ}
    (inc : StrictMonoOn W (Set.Ici 0)) (price : 0 < β) (unit : |s| = 1)
    (neutral : r = exp (-5 * β * (W 1 - W 0)))
    (weights : ∀ i ∈ S, 0 ≤ w i) (active : ∃ i ∈ S, 0 < w i)
    (holds : ∀ i ∈ S, 0 < h i)
    (response : ∀ i ∈ S, 0 < w i →
      m i / h i = exp (β * (W |z i - s| - W |s|) / 2)) :
    (∑ i ∈ S, w i * m i) / (∑ i ∈ S, w i * h i) = exp (log r / 10) ↔
      ∀ i ∈ S, 0 < w i → z i = s := by
  have e : log r / 10 = -(-log r / 5) / 2 := by ring
  rw [e]
  exact (mixture S w m h z weights active holds
    (fun i hi hw => axial inc price (calibration neutral) unit (response i hi hw))).2

/-- For an intact exchange at offset j, the endpoint debit in halves
is W |q-j| - W |j|. The premise here includes the independently
payable reference W |j| - W 0. A blank has j = 0. -/
theorem offset {q : ℝ} {j D : ℤ}
    (inc : StrictMonoOn W (Set.Ici 0)) (unit : W 1 - W 0 = 1)
    (paid : W |q - (j : ℝ)| - W 0 = (D : ℝ)) :
    q = (j : ℝ) ∨ 1 ≤ |q - (j : ℝ)| := by
  by_cases h : q = (j : ℝ)
  · exact Or.inl h
  right
  have pos := abs_pos.mpr (sub_ne_zero.mpr h)
  have start : (0 : ℝ) ∈ Set.Ici (0 : ℝ) := Set.mem_Ici.mpr le_rfl
  have price : 0 < (D : ℝ) := by
    rw [← paid]
    exact sub_pos.mpr (inc start (Set.mem_Ici.mpr pos.le) pos)
  have whole : (0 : ℤ) < D := by exact_mod_cast price
  have step : (1 : ℝ) ≤ (D : ℝ) := by exact_mod_cast (show (1 : ℤ) ≤ D by omega)
  apply (inc.le_iff_le (Set.mem_Ici.mpr zero_le_one) (Set.mem_Ici.mpr pos.le)).mp
  linarith

/-- A finite list of separately calibrated, intact crossings of the
same q covers an interval. This makes no claim that every q travels. -/
theorem interval {q : ℝ} {a b : ℤ}
    (inc : StrictMonoOn W (Set.Ici 0)) (unit : W 1 - W 0 = 1)
    (lo : (a : ℝ) ≤ q) (hi : q ≤ (b : ℝ))
    (paid : ∀ j ∈ Finset.Icc a b, ∃ D : ℤ, W |q - (j : ℝ)| - W 0 = (D : ℝ)) :
    ∃ j ∈ Finset.Icc a b, q = (j : ℝ) := by
  have inside : ⌊q⌋ ∈ Finset.Icc a b :=
    Finset.mem_Icc.mpr ⟨Int.le_floor.mpr lo, by simpa using Int.floor_le_floor hi⟩
  obtain ⟨_, debit⟩ := paid ⌊q⌋ inside
  have near : |q - (⌊q⌋ : ℝ)| < 1 := by
    rw [abs_of_nonneg (sub_nonneg.mpr (Int.floor_le q))]
    linarith [Int.lt_floor_add_one q]
  exact ⟨⌊q⌋, inside, (offset inc unit debit).resolve_right (not_le.mpr near)⟩

assert_no_sorry erasure
assert_no_sorry unit_writer
assert_no_sorry calibration
assert_no_sorry axial
assert_no_sorry mixture
assert_no_sorry saturated
assert_no_sorry offset
assert_no_sorry interval

end OPH.Duet.Erasure
