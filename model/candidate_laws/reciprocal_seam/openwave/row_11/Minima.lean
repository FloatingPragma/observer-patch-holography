import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.Real.Basic
import Mathlib.Data.Set.Disjoint
import Mathlib.Tactic.NormNum
import Mathlib.Logic.Relation
import Mathlib.Tactic.ByContra
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-!
# Local minima of a quadratic seam reading

Fix the charged inventory, the exterior references and the set of allowed
exchanges.  A plan gives the endpoint exchanges tested **separately** at
the same initial preparation. Its two assertions about the readings are
additivity of the changes and absence of cancellation at each seam.
The matching lemma gives the signs for nested or disjoint distal cuts.
The measured endpoint writes and the available moves are separate premises.

A zero gain or a path that writes nothing is allowed.  The work below
can omit any constant common to all preparations in the comparison.
-/

namespace ReciprocalSeam.Minima

variable {C S : Type*} [Fintype S]

/-- The weights incorporate the work convention and any common unit. -/
def work (w : S → ℝ) (f : C → S → ℝ) (x : C) : ℝ :=
  ∑ s, w s * f x s ^ 2

/-- Each proposed change is measured from x, with relays restored. -/
structure Plan (f : C → S → ℝ) (move : C → C → Prop) (x y : C) where
  n : ℕ
  one : Fin n → C
  allowed : ∀ i, move x (one i)
  total : ∀ s, f y s - f x s = ∑ i, (f (one i) s - f x s)
  aligned : ∀ s i j, 0 ≤ (f (one i) s - f x s) * (f (one j) s - f x s)

section Matching

open scoped Classical
variable {A : Type*} {cuts : S → Set A}

noncomputable def bit (u : Set A) (a : A) : ℝ := if a ∈ u then 1 else 0

/-- Two paths crossing one cut in opposite directions can be shortened
by exchanging their destinations. No other cut needs more crossings. -/
private theorem uncross
    (nested : ∀ s t, cuts s ⊆ cuts t ∨ cuts t ⊆ cuts s ∨ Disjoint (cuts s) (cuts t))
    {s : S} {a b c d : A} (ha : a ∈ cuts s) (hb : b ∉ cuts s)
    (hc : c ∉ cuts s) (hd : d ∈ cuts s) :
    (∑ t, ((bit (cuts t) d - bit (cuts t) a)^2 + (bit (cuts t) b - bit (cuts t) c)^2)) <
    (∑ t, ((bit (cuts t) b - bit (cuts t) a)^2 + (bit (cuts t) d - bit (cuts t) c)^2)) := by
  refine Finset.sum_lt_sum (fun t _ => ?_) ⟨s, Finset.mem_univ s, ?_⟩
  · have pair : bit (cuts t) a = bit (cuts t) d ∨ bit (cuts t) b = bit (cuts t) c := by
      rcases nested s t with h | h | h
      · left
        simp [bit, h ha, h hd]
      · right
        simp [bit, mt (@h b) hb, mt (@h c) hc]
      · left
        simp [bit, Set.disjoint_left.mp h ha, Set.disjoint_left.mp h hd]
    rcases pair with h | h <;> rw [h] <;> unfold bit <;> split_ifs <;> norm_num
  · norm_num [bit, ha, hb, hc, hd]

/-- Minimize the total number of seam crossings over all assignments of
deficits to surpluses. Opposite signs on one seam would permit uncrossing. -/
theorem laminar_matching
    (nested : ∀ s t, cuts s ⊆ cuts t ∨ cuts t ⊆ cuts s ∨ Disjoint (cuts s) (cuts t))
    {n : ℕ} (a b : Fin n → A) :
    ∃ p : Equiv.Perm (Fin n), ∀ s i j,
      0 ≤ (bit (cuts s) (b (p i)) - bit (cuts s) (a i)) *
          (bit (cuts s) (b (p j)) - bit (cuts s) (a j)) := by
  letI : Fintype (Equiv.Perm (Fin n)) :=
    Fintype.ofInjective (fun p : Equiv.Perm (Fin n) => (p : Fin n → Fin n))
      (fun _ _ h => Equiv.ext (congrFun h))
  let len (i j : Fin n) := ∑ t, (bit (cuts t) (b j) - bit (cuts t) (a i))^2
  obtain ⟨p, _, best⟩ := Finset.exists_min_image Finset.univ
    (fun p : Equiv.Perm (Fin n) => ∑ i, len i (p i)) Finset.univ_nonempty
  have no (s : S) (i j : Fin n) (hi : a i ∈ cuts s) (bi : b (p i) ∉ cuts s)
      (hj : a j ∉ cuts s) (bj : b (p j) ∈ cuts s) : False := by
    have ij : i ≠ j := fun eq => hj (eq ▸ hi)
    have less := uncross nested hi bi hj bj
    simp only [Finset.sum_add_distrib] at less
    have h : len i (p j) + len j (p i) < len i (p i) + len j (p j) := less
    have min := best ((Equiv.swap i j).trans p) (Finset.mem_univ _)
    have mem : j ∈ Finset.univ.erase i := Finset.mem_erase.mpr ⟨ij.symm, Finset.mem_univ j⟩
    have outside : (∑ k ∈ (Finset.univ.erase i).erase j, len k (p (Equiv.swap i j k))) =
        ∑ k ∈ (Finset.univ.erase i).erase j, len k (p k) := by
      refine Finset.sum_congr rfl fun k hk => ?_
      simp only [Finset.mem_erase] at hk
      rw [Equiv.swap_apply_of_ne_of_ne hk.2.1 hk.1]
    simp only [Equiv.trans_apply] at min
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i), ← Finset.sum_erase_add _ _ mem,
        ← Finset.sum_erase_add _ (fun k => len k (p (Equiv.swap i j k))) (Finset.mem_univ i),
        ← Finset.sum_erase_add _ _ mem, outside, Equiv.swap_apply_left, Equiv.swap_apply_right,
        add_assoc, add_assoc, add_le_add_iff_left] at min
    exact (not_le.mpr h) (by rwa [add_comm, add_comm (len i (p j))])
  refine ⟨p, fun s i j => ?_⟩
  by_cases hi : a i ∈ cuts s <;> by_cases bi : b (p i) ∈ cuts s <;>
    by_cases hj : a j ∈ cuts s <;> by_cases bj : b (p j) ∈ cuts s <;>
    norm_num [bit, hi, bi, hj, bj]
  · exact no s i j hi bi hj bj
  · exact no s j i hj bj hi bi

end Matching

theorem one_seam {n : ℕ} (a b : ℝ) (r : Fin n → ℝ)
    (total : b - a = ∑ i, (r i - a))
    (aligned : ∀ i j, 0 ≤ (r i - a) * (r j - a)) :
    ∑ i, (r i ^ 2 - a ^ 2) ≤ b ^ 2 - a ^ 2 := by
  have sq : ∑ i, (r i - a) ^ 2 ≤ (b - a) ^ 2 := by
    rw [total, pow_two, Finset.sum_mul]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [pow_two, Finset.mul_sum]
    exact Finset.single_le_sum (fun j _ => aligned i j) (Finset.mem_univ i)
  calc
    _ = ∑ i, ((r i - a) ^ 2 + 2 * a * (r i - a)) := by
      apply Finset.sum_congr rfl
      intros
      ring
    _ = ∑ i, (r i - a) ^ 2 + 2 * a * (b - a) := by
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← total]
    _ ≤ (b - a) ^ 2 + 2 * a * (b - a) := by gcongr
    _ = _ := by ring

variable {w : S → ℝ} {f : C → S → ℝ} {move : C → C → Prop} {x y : C}

/-- No assumption on the signs of the initial seam readings. -/
theorem work_bound (hw : ∀ s, 0 ≤ w s) (p : Plan f move x y) :
    ∑ i, (work w f (p.one i) - work w f x) ≤ work w f y - work w f x := by
  unfold work
  simp_rw [← Finset.sum_sub_distrib, ← mul_sub]
  rw [Finset.sum_comm]
  refine Finset.sum_le_sum fun s _ => ?_
  rw [← Finset.mul_sum]
  exact mul_le_mul_of_nonneg_left
    (one_seam (f x s) (f y s) (fun i => f (p.one i) s) (p.total s) (p.aligned s)) (hw s)

/-- Any lower comparison has a strictly descending individual exchange. -/
theorem single_descent (hw : ∀ s, 0 ≤ w s) (p : Plan f move x y)
    (lower : work w f y < work w f x) :
    ∃ i, work w f (p.one i) < work w f x := by
  by_contra! h
  have hn := Finset.sum_nonneg (s := Finset.univ) (fun i _ => sub_nonneg.mpr (h i))
  exact (not_le.mpr lower) (sub_nonneg.mp (hn.trans (work_bound hw p)))

/-- A minimum against all single exchanges beats every reachable comparison
for which there is an aligned plan. -/
theorem local_global (hw : ∀ s, 0 ≤ w s) (p : Plan f move x y)
    (least : ∀ z, move x z → work w f x ≤ work w f z) :
    work w f x ≤ work w f y := by
  by_contra! lower
  obtain ⟨i, hi⟩ := single_descent hw p lower
  exact (not_le.mpr hi) (least _ (p.allowed i))

theorem one_value (hw : ∀ s, 0 ≤ w s)
    (forward : Plan f move x y) (backward : Plan f move y x)
    (left : ∀ z, move x z → work w f x ≤ work w f z)
    (right : ∀ z, move y z → work w f y ≤ work w f z) :
    work w f x = work w f y :=
  le_antisymm (local_global hw forward left) (local_global hw backward right)

/-- For a tie no proposed exchange has to climb even a small barrier. -/
theorem flat_move (hw : ∀ s, 0 ≤ w s) (p : Plan f move x y)
    (least : ∀ z, move x z → work w f x ≤ work w f z)
    (tie : work w f x = work w f y) (i : Fin p.n) :
    work w f x = work w f (p.one i) := by
  have hn (j : Fin p.n) : 0 ≤ work w f (p.one j) - work w f x :=
    sub_nonneg.mpr (least _ (p.allowed j))
  have h := (Finset.single_le_sum (f := fun j => work w f (p.one j) - work w f x)
    (fun j _ => hn j) (Finset.mem_univ i)).trans (work_bound hw p)
  rw [← tie, sub_self] at h
  exact le_antisymm (least _ (p.allowed i)) (sub_nonpos.mp h)

/-- A progress witness can count misplaced lowers. It is used only for
termination. Every intermediate reading on this walk is a global minimum. -/
theorem tied_walk (hw : ∀ s, 0 ≤ w s) (distance : C → C → ℕ)
    (plans : ∀ a b, ∃ p : Plan f move a b,
      a ≠ b → ∃ i, distance (p.one i) b < distance a b)
    (least : ∀ z, move x z → work w f x ≤ work w f z)
    (tie : work w f x = work w f y) :
    Relation.ReflTransGen (fun a b => move a b ∧ work w f a = work w f b) x y := by
  induction h : distance x y using Nat.strong_induction_on generalizing x with
  | h n ih =>
    by_cases eq : x = y
    · rw [eq]
    obtain ⟨p, progress⟩ := plans x y
    obtain ⟨i, hi⟩ := progress eq
    have same := flat_move hw p least tie i
    have next : ∀ z, move (p.one i) z → work w f (p.one i) ≤ work w f z := by
      intro z _
      rw [← same]
      exact local_global hw (plans x z).choose least
    rw [h] at hi
    exact .head ⟨p.allowed i, same⟩ (ih _ hi next (same.symm.trans tie) rfl)

end ReciprocalSeam.Minima
