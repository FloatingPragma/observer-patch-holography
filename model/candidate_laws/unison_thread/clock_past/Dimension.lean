import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A finite dimension obstruction for the comparability test in DIMENSION_PLAN.md.
The two time orientations are combined. A compared pair may be null, but
an incomparable pair must be strictly spacelike. Exact reflection of the
tested pairs in one common chart is a hypothesis. Coordinates of comparison
events need not be independent or satisfy any additional relations.
-/

namespace Thread.OrderDimension

open Finset
noncomputable section

abbrev Event (d : ℕ) := ℝ × (Fin d → ℝ)

variable {d : ℕ} {I : Type*} [Fintype I]

def interval (p q : Event d) : ℝ :=
  (p.1 - q.1)^2 - ∑ j, (p.2 j - q.2 j)^2

/-- A common coordinate chart realizes all subsets of the sources. -/
def Shattered (x : I → Event d) : Prop :=
  ∀ s : Set I, ∃ p : Event d, ∀ i, i ∈ s ↔ 0 ≤ interval (x i) p

/-- Appending 1 converts affine dependence into linear dependence. -/
def lift (p : Event d) : ℝ × Event d := (1, p)

/-- A contrast annihilating constants and a coordinate removes any
common translation of that coordinate in its squared difference. -/
theorem translate (w r : I → ℝ) (hw : ∑ i, w i = 0)
    (hr : ∑ i, w i * r i = 0) (a b : ℝ) :
    ∑ i, w i * (r i - a)^2 = ∑ i, w i * (r i - b)^2 := by
  rw [← sub_eq_zero, ← sum_sub_distrib]
  calc
    _ = ∑ i, (w i * r i * (2*b - 2*a) + w i * (a^2-b^2)) :=
      sum_congr rfl fun _ _ => by ring
    _ = 0 := by rw [sum_add_distrib, ← sum_mul, ← sum_mul, hr, hw]; ring

/-- An affine dependence makes the weighted signed interval independent
of the event used to query the sources. -/
theorem constant (x : I → Event d) (w : I → ℝ)
    (dep : ∑ i, w i • lift (x i) = 0) (p q : Event d) :
    ∑ i, w i * interval (x i) p = ∑ i, w i * interval (x i) q := by
  have hw : ∑ i, w i = 0 := by
    simpa [lift, Prod.fst_sum] using congrArg Prod.fst dep
  have ht : ∑ i, w i * (x i).1 = 0 := by
    simpa [lift, Prod.fst_sum, Prod.snd_sum] using congrArg (fun u => u.2.1) dep
  have hx (j : Fin d) : ∑ i, w i * (x i).2 j = 0 := by
    simpa [lift, Prod.snd_sum, sum_apply] using congrArg (fun u => u.2.2 j) dep
  simp only [interval, mul_sub, mul_sum, sum_sub_distrib]
  refine congrArg₂ (· - ·) (translate w (fun i => (x i).1) hw ht p.1 q.1) ?_
  exact sum_comm.trans ((sum_congr rfl fun j _ =>
    translate w (fun i => (x i).2 j) hw (hx j) (p.2 j) (q.2 j)).trans sum_comm)

/-- Complementary tests chosen from the signs of the putative dependence
make every nonzero contribution strictly positive, even with null pairs. -/
theorem independent {x : I → Event d} (sh : Shattered x) :
    LinearIndependent ℝ (fun i => lift (x i)) := by
  refine Fintype.linearIndependent_iff.mpr fun w dep k => ?_
  by_contra hk
  let s : Set I := {i | 0 ≤ w i}
  obtain ⟨p, hp⟩ := sh s
  obtain ⟨q, hq⟩ := sh sᶜ
  have strict (i : I) (hi : w i ≠ 0) :
      0 < w i * (interval (x i) p - interval (x i) q) := by
    rcases hi.lt_or_gt with h | h
    · have hmiss : i ∉ s := not_le.mpr h
      have neg : interval (x i) p < 0 := lt_of_not_ge (mt (hp i).mpr hmiss)
      exact mul_pos_of_neg_of_neg h (sub_neg.mpr (neg.trans_le ((hq i).mp hmiss)))
    · have hhit : i ∈ s := h.le
      have neg : interval (x i) q < 0 :=
        lt_of_not_ge (mt (hq i).mpr (show i ∉ sᶜ from fun f => f hhit))
      exact mul_pos h (sub_pos.mpr (neg.trans_le ((hp i).mp hhit)))
  have pos : 0 < ∑ i, w i * (interval (x i) p - interval (x i) q) := by
    refine sum_pos' (fun i _ => ?_) ⟨k, mem_univ k, strict k hk⟩
    by_cases h : w i = 0
    · simp [h]
    · exact (strict i h).le
  simp only [mul_sub, sum_sub_distrib, constant x w dep p q, sub_self, lt_self_iff_false] at pos

theorem card_bound {x : I → Event d} (sh : Shattered x) :
    Fintype.card I ≤ d + 2 := by
  have h := (independent sh).fintype_card_le_finrank
  simp only [Event, Module.finrank_prod, Module.finrank_self, Module.finrank_pi,
    Fintype.card_fin] at h
  omega

variable {E J : Type*}

/-- The order relates earlier to later. Only source versus comparison
pairs are used, in either orientation. -/
def Pattern (R : E → E → Prop) (source : I → E) (test : J → E) : Prop :=
  ∀ s : Set I, ∃ j, ∀ i, i ∈ s ↔ R (source i) (test j) ∨ R (test j) (source i)

def Exact (R : E → E → Prop) (source : I → E) (test : J → E)
    (chart : E → Event d) : Prop :=
  ∀ i j, (R (source i) (test j) ∨ R (test j) (source i)) ↔
    0 ≤ interval (chart (source i)) (chart (test j))

/-- This implication requires no order assumptions on the untested pairs. -/
theorem order_bound {R : E → E → Prop} {source : I → E} {test : J → E}
    {chart : E → Event d} (pattern : Pattern R source test)
    (fit : Exact R source test chart) : Fintype.card I ≤ d + 2 := by
  apply card_bound (x := fun i => chart (source i))
  intro s
  obtain ⟨j, hj⟩ := pattern s
  exact ⟨chart (test j), fun i => (hj i).trans (fit i j)⟩

theorem obstruction {R : E → E → Prop} {source : Fin (d + 3) → E}
    {test : J → E} (pattern : Pattern R source test) :
    ¬ ∃ chart : E → Event d, Exact R source test chart := by
  rintro ⟨chart, fit⟩
  have h := order_bound pattern fit
  rw [Fintype.card_fin] at h
  omega

/-- One of each pair of complementary masks suffices after adding one
coordinate to the lift. This uses no values of any recorded hand sign. -/
def HalfPattern (x : I → Event d) : Prop :=
  ∀ s : Set I, ∃ p : Event d,
    (∀ i, i ∈ s ↔ 0 ≤ interval (x i) p) ∨
    (∀ i, i ∉ s ↔ 0 ≤ interval (x i) p)

def squareLift (p : Event d) : (ℝ × Event d) × ℝ :=
  (lift p, interval p 0)

private theorem support_zero (w f : I → ℝ)
    (hw : ∑ i, w i = 0) (hf : ∑ i, w i * f i = 0)
    (yes : ∀ i, 0 < w i → 0 ≤ f i)
    (no : ∀ i, w i < 0 → f i < 0) : ∀ i, w i = 0 := by
  have h (i : I) (_ : i ∈ univ) : 0 ≤ w i * f i := by
    rcases lt_trichotomy (w i) 0 with hi | hi | hi
    · exact (mul_pos_of_neg_of_neg hi (no i hi)).le
    · simp [hi]
    · exact mul_nonneg hi.le (yes i hi)
  have pos (i : I) (_ : i ∈ univ) : 0 ≤ w i := by
    by_contra! hi
    exact (mul_pos_of_neg_of_neg hi (no i hi)).ne'
      ((sum_eq_zero_iff_of_nonneg h).mp hf i (mem_univ i))
  exact fun i => (sum_eq_zero_iff_of_nonneg pos).mp hw i (mem_univ i)

theorem half_independent {x : I → Event d} (sh : HalfPattern x) :
    LinearIndependent ℝ (fun i => squareLift (x i)) := by
  refine Fintype.linearIndependent_iff.mpr fun w dep k => ?_
  have aff : ∑ i, w i • lift (x i) = 0 := by
    simpa [squareLift, Prod.fst_sum] using congrArg Prod.fst dep
  have hw : ∑ i, w i = 0 := by
    simpa [lift, Prod.fst_sum] using congrArg Prod.fst aff
  obtain ⟨p,hp⟩ := sh {i | 0 ≤ w i}
  let f (i : I) := interval (x i) p
  have hf : ∑ i, w i * f i = 0 := by
    unfold f
    rw [constant x w aff p 0]
    simpa [squareLift, Prod.snd_sum] using congrArg Prod.snd dep
  rcases hp with same | opposite
  · exact support_zero w f hw hf
      (fun i hi => (same i).mp hi.le)
      (fun i hi => lt_of_not_ge (mt (same i).mpr (not_le.mpr hi))) k
  · have hz := support_zero (fun i => -w i) f
      (by simp [sum_neg_distrib, hw]) (by simp [neg_mul, sum_neg_distrib, hf])
      (fun i hi => (opposite i).mp (not_le.mpr (neg_pos.mp hi)))
      (fun i hi => lt_of_not_ge (fun he => (opposite i).mpr he (neg_neg_iff_pos.mp hi).le)) k
    exact neg_eq_zero.mp hz

theorem half_obstruction {x : Fin (d + 4) → Event d} : ¬ HalfPattern x := by
  intro sh
  have h := (half_independent sh).fintype_card_le_finrank
  simp only [Event, Module.finrank_prod, Module.finrank_self, Module.finrank_pi,
    Fintype.card_fin] at h
  omega

assert_no_sorry half_independent
assert_no_sorry half_obstruction

assert_no_sorry constant
assert_no_sorry independent
assert_no_sorry order_bound
assert_no_sorry obstruction

end
end Thread.OrderDimension
