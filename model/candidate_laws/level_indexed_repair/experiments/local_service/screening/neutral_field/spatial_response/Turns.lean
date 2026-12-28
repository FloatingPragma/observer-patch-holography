import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Group.Int
import Mathlib.Logic.Function.Iterate
import Mathlib.Tactic.ByContra

/-! # Comparing two cleared cyclic-door histories

Use side numbers relative to the common initial ready door. If n issues have
occurred, the next side is n modulo three and its predecessor is n−1 modulo
three, including sites that did not issue in the exposure.

For an integer proposed full-turn difference k, subtract k from the plus-minus
issue difference on each of a site's three sides. The three residuals sum to
r = n₊−n₋−3k. Their divergence vanishes at each working station precisely when
the proposed turns account for the difference of grants there, for equal
opening and closing holdings. Aggregate parallel sides to the same target.
The sink has no outgoing residual. The last-side reachability hypotheses below
are physical conditions on the two cleared rotor configurations.
-/

namespace OPH.PaidDoorTurns

/-- Count on side d ∈ {0,1,2} in a cyclic prefix of n ≥ 0 issues. -/
def count (n d : ℤ) := (n + 2 - d) / 3

theorem prefix_nonnegative (p m k d : ℤ) (h : 0 ≤ p - m - 3*k) :
    0 ≤ count p d - count m d - k := by unfold count; omega

theorem positive_on_last (p m k : ℤ) (h : 0 < p - m - 3*k) :
    0 < count p ((p-1)%3) - count m ((p-1)%3) - k := by unfold count; omega

theorem whole_turn (p m k d : ℤ) (h : p-m = 3*k) :
    count p d - count m d = k := by unfold count; omega

/-- Modulo three, a common initial hand cancels. A return of every hand
supplies the integer number of complete turns at every working site. -/
theorem same_hands_iff {V : Type*} (p m : V → ℤ) :
    (∀ u, p u % 3 = m u % 3) ↔
      ∃ k : V → ℤ, ∀ u, p u - m u = 3 * k u := by
  constructor
  · intro equal
    refine ⟨fun u => (p u - m u) / 3, ?_⟩
    intro u
    have := equal u
    change p u - m u = 3 * ((p u - m u) / 3)
    omega
  · rintro ⟨k, h⟩ u
    have := h u
    omega

section Finite
variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Every balanced set has equal outward and inward residual flow. -/
theorem cut (F : V → V → ℤ) (S : Finset V)
    (balance : ∀ u ∈ S, ∑ v, F u v = ∑ v, F v u) :
    ∑ u ∈ S, ∑ v ∈ Sᶜ, F u v = ∑ u ∈ S, ∑ v ∈ Sᶜ, F v u := by
  have split (G : V → V → ℤ) :
      (∑ u ∈ S, ∑ v ∈ S, G u v) + (∑ u ∈ S, ∑ v ∈ Sᶜ, G u v)
        = ∑ u ∈ S, ∑ v, G u v := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl (fun u _ => Finset.sum_add_sum_compl S _)
  have total := Finset.sum_congr rfl balance
  rw [← split F, ← split (fun u v => F v u)] at total
  have swap : (∑ u ∈ S, ∑ v ∈ S, F v u) = ∑ u ∈ S, ∑ v ∈ S, F u v :=
    Finset.sum_comm
  rw [swap] at total
  exact add_left_cancel total

/-- Positive residuals cannot fill a nonempty set if the positive terminal
last-side map from each member eventually reaches the sink. -/
private theorem no_positive (F : V → V → ℤ) (r : V → ℤ) (root : V)
    (last : V → V) (zero : r root = 0)
    (balance : ∀ u, u ≠ root → ∑ v, F u v = ∑ v, F v u)
    (nonneg : ∀ u, 0 < r u → ∀ v, 0 ≤ F u v)
    (nonpos : ∀ u, r u ≤ 0 → ∀ v, F u v ≤ 0)
    (strict : ∀ u, 0 < r u → 0 < F u (last u))
    (reach : ∀ u, ∃ n : ℕ, last^[n] u = root) : ∀ u, r u ≤ 0 := by
  let S := Finset.univ.filter (fun u => 0 < r u)
  have mem (u : V) : u ∈ S ↔ 0 < r u := by simp [S]
  have conservation : ∀ u ∈ S, ∑ v, F u v = ∑ v, F v u := by
    intro u hu
    apply balance
    rintro rfl
    exact (show ¬ 0 < r u by simp [zero]) ((mem u).mp hu)
  have outside : ∀ u ∈ Sᶜ, ∀ v, F u v ≤ 0 := by
    intro u hu
    exact nonpos u (le_of_not_gt (fun h => (Finset.mem_compl.mp hu) ((mem u).mpr h)))
  have upper : (∑ u ∈ S, ∑ v ∈ Sᶜ, F u v) ≤ 0 := by
    rw [cut F S conservation]
    exact Finset.sum_nonpos (fun u _ => Finset.sum_nonpos (fun v hv => outside v hv u))
  have closed (u : V) (hu : u ∈ S) : last u ∈ S := by
    by_contra h
    have one : F u (last u) ≤ ∑ v ∈ Sᶜ, F u v :=
      Finset.single_le_sum (fun v _ => nonneg u ((mem u).mp hu) v) (Finset.mem_compl.mpr h)
    have row : (∑ v ∈ Sᶜ, F u v) ≤ ∑ t ∈ S, ∑ v ∈ Sᶜ, F t v :=
      Finset.single_le_sum (fun t ht => Finset.sum_nonneg
        (fun v _ => nonneg t ((mem t).mp ht) v)) hu
    exact (not_lt_of_ge (one.trans (row.trans upper))) (strict u ((mem u).mp hu))
  intro u
  by_contra! pos
  obtain ⟨n, hn⟩ := reach u
  have stays : ∀ k : ℕ, last^[k] u ∈ S := by
    intro k
    induction k with
    | zero => exact (mem u).mpr pos
    | succ k ih => simpa only [Function.iterate_succ_apply'] using closed _ ih
  have hroot := stays n
  rw [hn] at hroot
  have := (mem root).mp hroot
  omega

/-- A balanced signed residual with cyclic signs and sink-rooted last sides
in both arms vanishes in total at each site. For cyclic prefixes this gives
n₊−n₋ = 3k, and `whole_turn` gives the exact per-side reading. -/
theorem residual_zero (F : V → V → ℤ) (r : V → ℤ) (root : V)
    (plus minus : V → V) (zero : r root = 0)
    (balance : ∀ u, u ≠ root → ∑ v, F u v = ∑ v, F v u)
    (pos : ∀ u, 0 ≤ r u → ∀ v, 0 ≤ F u v)
    (neg : ∀ u, r u ≤ 0 → ∀ v, F u v ≤ 0)
    (lastPlus : ∀ u, 0 < r u → 0 < F u (plus u))
    (lastMinus : ∀ u, r u < 0 → F u (minus u) < 0)
    (reachPlus : ∀ u, ∃ n : ℕ, plus^[n] u = root)
    (reachMinus : ∀ u, ∃ n : ℕ, minus^[n] u = root) : ∀ u, r u = 0 := by
  have hi := no_positive F r root plus zero balance (fun u h => pos u h.le) neg lastPlus reachPlus
  have lo := no_positive (fun u v => -F u v) (fun u => -r u) root minus (by simp [zero])
    (fun u hu => by simpa only [Finset.sum_neg_distrib] using congrArg Neg.neg (balance u hu))
    (fun u h v => neg_nonneg.mpr (neg u (neg_pos.mp (show 0 < -r u from h)).le v))
    (fun u h v => neg_nonpos.mpr (pos u (neg_nonpos.mp (show -r u ≤ 0 from h)) v))
    (fun u h => neg_pos.mpr (lastMinus u (neg_pos.mp (show 0 < -r u from h)))) reachMinus
  intro u
  exact le_antisymm (hi u) (neg_nonpos.mp (show -r u ≤ 0 from lo u))

end Finite
end OPH.PaidDoorTurns
