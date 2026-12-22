import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite obstruction to representing recorded separation tests by one chart.
An arbitrary bias per anchor and a different threshold at every probe are allowed.
Admitting a comparable pair by a light cone and excluding a missing pair as
spacelike are interpretation hypotheses. -/

namespace Shuttle.Separation

open Finset

variable {d n : ℕ}

def separates (x : Fin n → Fin d → ℝ) (bias : Fin n → ℝ) : Prop :=
  ∀ S : Fin n → Prop, (∃ i, S i) → (∃ i, ¬ S i) →
    ∃ (q : Fin d → ℝ) (b : ℝ), ∀ i,
      bias i + b + ∑ k, x i k * q k ≤ 0 ↔ S i

theorem dependence (x : Fin n → Fin d → ℝ) (many : d + 1 < n) :
    ∃ w : Fin n → ℝ, ∑ i, w i = 0 ∧
      (∀ k, ∑ i, w i * x i k = 0) ∧ ∃ i, w i ≠ 0 := by
  let v : Fin n → Fin (d+1) → ℝ := fun i => Fin.cons 1 (x i)
  have dep : ¬ LinearIndependent ℝ v := by
    intro hi
    have lim := hi.fintype_card_le_finrank
    simp at lim
    exact (not_le_of_gt many) lim
  obtain ⟨w, zero, nz⟩ := Fintype.not_linearIndependent_iff.mp dep
  refine ⟨w, ?_, ?_, nz⟩
  · simpa [v, Finset.sum_apply] using congrFun zero 0
  · intro k
    simpa [v, Finset.sum_apply] using congrFun zero k.succ

theorem negative {x : Fin n → Fin d → ℝ} {bias w : Fin n → ℝ}
    (hp : separates x bias) (zero : ∑ i, w i = 0)
    (hx : ∀ k, ∑ i, w i * x i k = 0) (nz : ∃ i, w i ≠ 0) :
    ∑ i, w i * bias i < 0 := by
  obtain ⟨i, hi⟩ := nz
  have pos : ∃ j, 0 < w j := by
    by_contra! h
    have hh := sum_neg' (s := univ) (fun j _ => h j)
      ⟨i, mem_univ i, lt_of_le_of_ne (h i) hi⟩
    linarith
  have neg : ∃ j, w j < 0 := by
    by_contra! h
    have hh := sum_pos' (s := univ) (fun j _ => h j)
      ⟨i, mem_univ i, lt_of_le_of_ne (h i) (Ne.symm hi)⟩
    linarith
  obtain ⟨j,hj⟩ := neg
  obtain ⟨q,b,H⟩ := hp (fun k => 0 < w k) pos ⟨j, not_lt.mpr hj.le⟩
  let g (k : Fin n) := bias k + b + ∑ a, x k a * q a
  have strict (k : Fin n) (hk : w k < 0) : 0 < g k :=
    lt_of_not_ge fun h => (not_lt.mpr hk.le) ((H k).mp h)
  have sum : ∑ k, w k * g k < 0 := by
    apply sum_neg'
    · intro k _
      rcases lt_trichotomy (w k) 0 with hl | he | hr
      · exact (mul_neg_of_neg_of_pos hl (strict k hl)).le
      · simp [he]
      · exact mul_nonpos_of_nonneg_of_nonpos hr.le ((H k).mpr hr)
    · exact ⟨j, mem_univ j, mul_neg_of_neg_of_pos hj (strict j hj)⟩
  have cross : ∑ k, w k * (∑ a, x k a * q a) = 0 := by
    simp only [mul_sum, ← mul_assoc]
    rw [sum_comm]
    simp only [← sum_mul, hx, zero_mul, sum_const_zero]
  simpa only [g, mul_add, sum_add_distrib, cross, ← sum_mul, zero, zero_mul,
    add_zero] using sum

theorem bound {x : Fin n → Fin d → ℝ} {bias : Fin n → ℝ}
    (hp : separates x bias) : n ≤ d + 1 := by
  by_contra! bad
  obtain ⟨w,h,hx,nz⟩ := dependence x bad
  have a := negative hp h hx nz
  have b := negative (w := fun i => -w i) hp (by simp [h])
    (by intro k; simp [hx]) (by simpa using nz)
  simp only [neg_mul, sum_neg_distrib] at b
  linarith

/-- A flat chart uses positive squared distance for a spacelike pair. -/
structure Event where
  t : ℝ
  x : ℝ
  y : ℝ
  z : ℝ

def gap (p q : Event) : ℝ :=
  (p.x-q.x)^2 + (p.y-q.y)^2 + (p.z-q.z)^2 - (p.t-q.t)^2

def norm (p : Event) : ℝ := p.x^2 + p.y^2 + p.z^2 - p.t^2

/-- Even with a threshold chosen afresh for each comparison, six events
in a common 3+1 chart cannot exhibit all 62 nontrivial splits. -/
theorem no_flat (p : Fin 6 → Event)
    (panel : ∀ S : Fin 6 → Prop, (∃ i, S i) → (∃ i, ¬ S i) →
      ∃ (q : Event) (c : ℝ), ∀ i, gap (p i) q ≤ c ↔ S i) : False := by
  let x : Fin 6 → Fin 4 → ℝ := fun i k =>
    if k = 0 then (p i).x else if k = 1 then (p i).y else
      if k = 2 then (p i).z else (p i).t
  have fits : separates x (fun i => norm (p i)) := by
    intro S a b
    obtain ⟨q,c,h⟩ := panel S a b
    let y : Fin 4 → ℝ := fun k =>
      if k = 0 then -2*q.x else if k = 1 then -2*q.y else
        if k = 2 then -2*q.z else 2*q.t
    refine ⟨y, norm q - c, ?_⟩
    intro i
    rw [← h, ← sub_nonpos (a := gap (p i) q)]
    have he : norm (p i) + (norm q - c) + ∑ k, x i k * y k = gap (p i) q - c := by
      simp [Fin.sum_univ_succ, x, y, norm, gap]
      ring
    rw [he]
  have impossible := bound fits
  exact (by decide : ¬ (6 ≤ 4 + 1)) impossible

/-- Five events would suffice if the anchors were simultaneous. -/
theorem no_slice (p : Fin 5 → Event) (t : ℝ) (same : ∀ i, (p i).t = t)
    (panel : ∀ S : Fin 5 → Prop, (∃ i, S i) → (∃ i, ¬ S i) →
      ∃ (q : Event) (c : ℝ), ∀ i, gap (p i) q ≤ c ↔ S i) : False := by
  let x : Fin 5 → Fin 3 → ℝ := fun i k =>
    if k = 0 then (p i).x else if k = 1 then (p i).y else (p i).z
  have fits : separates x (fun i => norm (p i)) := by
    intro S a b
    obtain ⟨q,c,h⟩ := panel S a b
    let y : Fin 3 → ℝ := fun k =>
      if k = 0 then -2*q.x else if k = 1 then -2*q.y else -2*q.z
    refine ⟨y, norm q - c + 2*t*q.t, ?_⟩
    intro i
    rw [← h, ← sub_nonpos (a := gap (p i) q)]
    have he : norm (p i) + (norm q - c + 2*t*q.t) + ∑ k, x i k * y k =
        gap (p i) q - c := by
      simp [Fin.sum_univ_succ, x, y, norm, gap, same]
      ring
    rw [he]
  have impossible := bound fits
  exact (by decide : ¬ (5 ≤ 3 + 1)) impossible

assert_no_sorry bound
assert_no_sorry no_flat
assert_no_sorry no_slice
#print axioms no_flat
#print axioms no_slice

end Shuttle.Separation
