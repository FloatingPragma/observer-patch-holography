import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Whole-turn certificates on a finite door stack with a collector. Counts are
individual paid tickets. Multiple doors may have the same receiver. -/
namespace WholeTurn

open scoped BigOperators
variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Working-site balance implies balance at the collector by summing both ends
of every ticket. A positive residual at a home then forces a positive residual
at its last payee, which is impossible when every such edge lowers rank. -/
theorem residual_vanishes (F : V → V → ℕ) (sink : V) (last : V → V) (rank : V → ℕ)
    (quiet : ∀ v, F sink v = 0)
    (balanced : ∀ u, u ≠ sink → (∑ v, F u v) = ∑ v, F v u)
    (descending : ∀ u, u ≠ sink → 0 < ∑ v, F u v → rank (last u) < rank u)
    (last_ticket : ∀ u, 0 < ∑ v, F u v → 0 < F u (last u)) :
    ∀ u v, F u v = 0 := by
  classical
  have total : (∑ u, ∑ v, F u v) = ∑ u, ∑ v, F v u := Finset.sum_comm
  have rest : (∑ u ∈ Finset.univ.erase sink, ∑ v, F u v) =
      ∑ u ∈ Finset.univ.erase sink, ∑ v, F v u := by
    apply Finset.sum_congr rfl
    intro u hu
    exact balanced u (Finset.ne_of_mem_erase hu)
  have left := Finset.sum_erase_add Finset.univ (fun u => ∑ v, F u v) (Finset.mem_univ sink)
  have right := Finset.sum_erase_add Finset.univ (fun u => ∑ v, F v u) (Finset.mem_univ sink)
  dsimp only at left right
  have all_balanced (u : V) : (∑ v, F u v) = ∑ v, F v u := by
    by_cases h : u = sink
    · subst u
      omega
    · exact balanced u h
  have no_payer : ∀ k u, rank u = k → (∑ v, F u v) = 0 := by
    intro k
    induction k using Nat.strong_induction_on with
    | h k ih =>
      intro u hu
      by_contra active
      have pos : 0 < ∑ v, F u v := Nat.pos_of_ne_zero active
      have work : u ≠ sink := by
        intro e
        subst u
        simp [quiet] at pos
      have smaller := descending u work pos
      have stopped := ih (rank (last u)) (hu ▸ smaller) (last u) rfl
      have included : F u (last u) ≤ ∑ v, F v (last u) :=
        Finset.single_le_sum (fun i _ => Nat.zero_le (F i (last u))) (Finset.mem_univ u)
      rw [← all_balanced, stopped] at included
      have := last_ticket u pos
      omega
  intro u v
  have included : F u v ≤ ∑ w, F u w :=
    Finset.single_le_sum (fun i _ => Nat.zero_le (F u i)) (Finset.mem_univ v)
  rw [no_payer (rank u) u rfl] at included
  omega

/-- Tickets to v in the next count issues of u after skipping its first skip. -/
def tickets (door : V → ℕ → V) (u v : V) (skip count : ℕ) : ℕ :=
  ∑ k ∈ Finset.range count, if door u (skip + k) = v then 1 else 0

private theorem row_total (door : V → ℕ → V) (u : V) (skip count : ℕ) :
    (∑ v, tickets door u v skip count) = count := by
  unfold tickets
  rw [Finset.sum_comm]
  simp

/-- Least action bounds every actual issue prefix by the proposed count.
At equal working-site endpoints the unused suffix balances; its own final
ticket is the proposed last exit whenever the suffix is nonempty. -/
theorem exact_issues (door : V → ℕ → V) (sink : V) (rank opening finish : V → ℕ)
    (actual planned : V → ℕ) (prefix_bound : ∀ u, actual u ≤ planned u)
    (collector : planned sink = 0)
    (account : ∀ u, u ≠ sink →
      opening u + (∑ v, tickets door v u 0 (actual v)) = finish u + actual u)
    (certificate : ∀ u, u ≠ sink →
      opening u + (∑ v, tickets door v u 0 (planned v)) = finish u + planned u)
    (rooted : ∀ u, u ≠ sink → 0 < planned u → rank (door u (planned u - 1)) < rank u) :
    actual = planned := by
  classical
  let F (u v : V) := tickets door u v (actual u) (planned u - actual u)
  have row (u : V) : (∑ v, F u v) = planned u - actual u := row_total ..
  have split (v u : V) :
      tickets door v u 0 (planned v) = tickets door v u 0 (actual v) + F v u := by
    have cut : planned v = actual v + (planned v - actual v) := by have := prefix_bound v; omega
    unfold F tickets
    conv_lhs => rw [cut, Finset.sum_range_add]
    simp
  have column (u : V) : (∑ v, tickets door v u 0 (planned v)) =
      (∑ v, tickets door v u 0 (actual v)) + ∑ v, F v u := by
    simp_rw [split]
    exact Finset.sum_add_distrib
  apply funext
  intro home
  have empty := residual_vanishes F sink (fun u => door u (planned u - 1)) rank
    (by intro v; simp [F, collector, tickets])
    (by
      intro u hu
      rw [row]
      have a := account u hu
      have b := certificate u hu
      rw [column] at b
      omega)
    (by
      intro u hu h
      rw [row] at h
      exact rooted u hu (by omega))
    (by
      intro u h
      rw [row] at h
      have key : actual u + (planned u - actual u - 1) = planned u - 1 := by omega
      have member : planned u - actual u - 1 ∈ Finset.range (planned u - actual u) :=
        Finset.mem_range.mpr (by omega)
      have term := Finset.single_le_sum
        (f := fun k => if door u (actual u + k) = door u (planned u - 1) then 1 else (0 : ℕ))
        (fun _ _ => Nat.zero_le _) member
      simpa [F, tickets, key, Nat.succ_le_iff] using term)
  have zero : (∑ v, F home v) = 0 := by simp [empty]
  rw [row] at zero
  have := prefix_bound home
  omega

omit [Fintype V] [DecidableEq V] in
private theorem repeated_door (route : ℕ → V) (cycle : ∀ k, route (k + 3) = route k)
    (k t : ℕ) : route (3 * t + k) = route k := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [show 3 * (t + 1) + k = (3 * t + k) + 3 by omega, cycle, ih]

omit [Fintype V] in
/-- These are directed edge counts including multiplicity when several of the
three doors lead to the collector. Each complete block pays the same door word. -/
theorem paid_word (door : V → ℕ → V) (cycle : ∀ u k, door u (k + 3) = door u k)
    (u v : V) (turns : ℕ) :
    tickets door u v 0 (3 * turns) = turns * tickets door u v 0 3 := by
  induction turns with
  | zero => simp [tickets]
  | succ t ih =>
    rw [Nat.succ_mul t _, ← ih, Nat.mul_succ 3 t]
    unfold tickets
    simp only [Finset.sum_range_add, Nat.zero_add]
    simp_rw [repeated_door (door u) (cycle u)]

/-- A cost certificate for complete turns predicts the count at every payer.
Cyclicity identifies its final door with the observed warm-up last exit. -/
theorem whole_turn_counts (door : V → ℕ → V) (sink : V) (rank opening finish : V → ℕ)
    (cycle : ∀ u k, door u (k + 3) = door u k)
    (actual turns : V → ℕ) (prefix_bound : ∀ u, actual u ≤ 3 * turns u)
    (collector : turns sink = 0)
    (account : ∀ u, u ≠ sink →
      opening u + (∑ v, tickets door v u 0 (actual v)) = finish u + actual u)
    (certificate : ∀ u, u ≠ sink →
      opening u + (∑ v, tickets door v u 0 (3 * turns v)) = finish u + 3 * turns u)
    (rooted : ∀ u, u ≠ sink → 0 < turns u → rank (door u 2) < rank u) :
    ∀ u, actual u = 3 * turns u := by
  have done := exact_issues door sink rank opening finish actual (fun u => 3 * turns u)
    prefix_bound (by simp [collector]) account certificate (by
      intro u hu positive
      change 0 < 3 * turns u at positive
      change rank (door u (3 * turns u - 1)) < rank u
      rw [show 3 * turns u - 1 = 3 * (turns u - 1) + 2 by omega,
        repeated_door (door u) (cycle u)]
      exact rooted u hu (by omega))
  exact congrFun done

assert_no_sorry residual_vanishes
assert_no_sorry exact_issues
assert_no_sorry paid_word
assert_no_sorry whole_turn_counts

end WholeTurn
