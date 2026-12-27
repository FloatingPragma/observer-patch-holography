import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Sum
import Mathlib.Data.Real.Sqrt
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# The count lemma of a trivalent gate

WHAT IS READ.  The door counters of a fixed wiring during one window. `dest u d` is the
destination of door `d` of the working home `u`: a working home or a terminal. `n u d` is the
number of payments through that door, `f u` the external additions at `u`, `s₀ u` the stock of
`u` before the additions and `s₁ u` its stock at the end. The intake of a terminal is the sum of
the counts of the doors that enter it (`received`).

WHAT IS ASSUMED.  Stocks balance at every working home: final stock plus payments out equals
initial stock plus additions plus payments in. Terminals pay nothing back. `h` is a function on
homes and terminals that is harmonic at every working home, `3 h(u) = ∑_d h(dest u d)`; for the
count at a gate `a` it is one at `a` and zero at every other terminal. For the bound, the wiring
is reciprocal (between two working homes there are as many doors in one direction as in the
other), at most three doors enter `a`, and the three door counts of each home differ by at most
one. The last holds when a home sends its payments through its doors in cyclic order
(`handCount_le`).

WHAT FOLLOWS.
* `count_identity` and `count_identity_gate`: the exact identity (1) of the count lemma,
  `H_a - ∑_u f_u h(u) = ∑_{u,d} e_{ud} (h(v_{ud}) - h(u)) - ∑_u (s¹_u - s⁰_u) h(u)`, where
  `e_{ud}` is the excess of a door count over an equal split of the home's payments.
* `sum_excess_sq_le`: the squared excesses sum to at most `2/3` per paying home.
* `energy_le_of_boundary` and `sum_sq_door_diff_le`: on a reciprocal wiring a harmonic function
  has the least energy among the functions with its terminal values, and the squared differences
  of `h` across the departing doors sum to at most six.
* `count_error_le`, `gate_count_le`, `storage_corrected_count_le` and `gate_count_le_of_card`:
  with at most `N` paying homes the error term is at most `2 √N`, so the intake of the gate
  differs from `∑_u f_u h(u)` by at most `2 √N` when the weighted stock has the same value before
  the additions and at the end.
* `two_mul_sqrt_lt`: the allowance `⌊√(4N)⌋ + 1` exceeds `2 √N`.

The identity and the bound hold for every function with the stated harmonic equations and
terminal values. Existence of such a function, and its reading as a first-hit probability, are
not used. The module proves no statement about a schedule.

Axiom audit.  The module adds no axiom and uses no native decision procedure. The audit lines at
the end of the file show at most `propext`, `Classical.choice` and `Quot.sound`.
-/

namespace OPH.GateCountBound

open Finset

/-! ## Three door counts -/

/-- Three reals within one of each other have squared differences summing to at most two. -/
theorem sq_diff_sum_le (a b c : ℝ) (hab : a ≤ b + 1) (hba : b ≤ a + 1) (hbc : b ≤ c + 1)
    (hcb : c ≤ b + 1) (hac : a ≤ c + 1) (hca : c ≤ a + 1) :
    (a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2 ≤ 2 := by
  rcases le_total a b with h1 | h1 <;> rcases le_total b c with h2 | h2 <;>
    rcases le_total a c with h3 | h3 <;>
    nlinarith [mul_nonneg (sub_nonneg.2 h1) (sub_nonneg.2 h2),
      mul_nonneg (sub_nonneg.2 h1) (sub_nonneg.2 h3), mul_nonneg (sub_nonneg.2 h2) (sub_nonneg.2 h3)]

/-- **The excess of one home.** Three door counts within one of each other have squared excesses
over an equal split summing to at most `2/3`. -/
theorem excess_sq_sum_le (c : Fin 3 → ℝ) (hc : ∀ d d', c d ≤ c d' + 1) :
    ∑ d, (c d - (∑ d', c d') / 3) ^ 2 ≤ 2 / 3 := by
  have key := sq_diff_sum_le (c 0) (c 1) (c 2) (hc 0 1) (hc 1 0) (hc 1 2) (hc 2 1) (hc 0 2)
    (hc 2 0)
  have e : ∑ d, (c d - (∑ d', c d') / 3) ^ 2 =
      ((c 0 - c 1) ^ 2 + (c 1 - c 2) ^ 2 + (c 2 - c 0) ^ 2) / 3 := by
    simp only [Fin.sum_univ_three]
    ring
  rw [e]
  linarith

/-- The number of the first `m` payments of a home that leave through door `d`, when the home
sends its payments through its three doors in cyclic order, starting at door `c`. -/
def handCount (c m : ℕ) (d : Fin 3) : ℕ :=
  ((range m).filter fun j => (c + j) % 3 = d.val).card

/-- One more payment adds one to the door it leaves through. -/
theorem handCount_succ (c m : ℕ) (d : Fin 3) :
    handCount c (m + 1) d = handCount c m d + if (c + m) % 3 = d.val then 1 else 0 := by
  unfold handCount
  rw [Finset.range_add_one, Finset.filter_insert]
  split_ifs with hm
  · rw [Finset.card_insert_of_notMem (by simp)]
  · rw [Nat.add_zero]

/-- The count of a door in closed form. -/
theorem handCount_eq (c m : ℕ) (d : Fin 3) :
    handCount c m d = (m + 2 - (d.val + 3 - c % 3) % 3) / 3 := by
  have hd := d.isLt
  induction m with
  | zero =>
    simp only [handCount, Finset.range_zero, Finset.filter_empty, Finset.card_empty]
    omega
  | succ m ih =>
    rw [handCount_succ, ih]
    split_ifs with hm <;> omega

/-- **The cyclic hand.** A home that sends its payments through its three doors in cyclic order
has door counts within one of each other. -/
theorem handCount_le (c m : ℕ) (d d' : Fin 3) : handCount c m d ≤ handCount c m d' + 1 := by
  rw [handCount_eq, handCount_eq]
  have := d.isLt
  have := d'.isLt
  omega

/-- The door counts of the cyclic hand add up to the payments sent. -/
theorem sum_handCount (c m : ℕ) : ∑ d, handCount c m d = m := by
  rw [Fin.sum_univ_three, handCount_eq, handCount_eq, handCount_eq]
  simp only [Fin.val_zero, Fin.val_one, Fin.val_two]
  omega

/-- The allowance `⌊√(4N)⌋ + 1` of the reader exceeds `2 √N`. -/
theorem two_mul_sqrt_lt (N : ℕ) : 2 * Real.sqrt N < Nat.sqrt (4 * N) + 1 := by
  have h := Real.real_sqrt_lt_nat_sqrt_succ (a := 4 * N)
  have e : Real.sqrt ((4 * N : ℕ) : ℝ) = 2 * Real.sqrt N := by
    push_cast
    rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4), show (4 : ℝ) = 2 ^ 2 by norm_num,
      Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 2)]
  rw [e] at h
  exact h

/-! ## Doors, harmonic functions and energy -/

section Doors

variable {U B : Type*}

/-- At a working home where `h` is harmonic, the differences of `h` across its three doors sum
to zero. -/
theorem sum_door_diff_eq_zero (dest : U → Fin 3 → U ⊕ B) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (u : U) :
    ∑ d, (h (dest u d) - h (Sum.inl u)) = 0 := by
  rw [Finset.sum_sub_distrib, ← hharm u, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  norm_num

/-- The weight of a door in the energy: one half for a door to a working home, whose reverse
door is counted as well, and one for a door to a terminal. -/
noncomputable def doorWeight : U ⊕ B → ℝ := Sum.elim (fun _ => 1 / 2) (fun _ => 1)

/-- Every door weighs at least one half. -/
theorem doorWeight_ge_half (x : U ⊕ B) : 1 / 2 ≤ doorWeight x := by
  cases x with
  | inl v => norm_num [doorWeight]
  | inr b => norm_num [doorWeight]

/-- Door weights are nonnegative. -/
theorem doorWeight_nonneg (x : U ⊕ B) : 0 ≤ doorWeight x :=
  le_trans (by norm_num) (doorWeight_ge_half x)

variable [Fintype U]

/-- The payments that the working home `u` sends: the sum of its three door counts. -/
def paid (n : U → Fin 3 → ℕ) (u : U) : ℕ := ∑ d, n u d

/-- The excess of the count of door `d` of home `u` over an equal split of the home's
payments. -/
noncomputable def excess (n : U → Fin 3 → ℕ) (u : U) (d : Fin 3) : ℝ :=
  (n u d : ℝ) - (paid n u : ℝ) / 3

/-- **The excess of all homes.** If the three door counts of every home differ by at most one,
the squared excesses of all doors sum to at most `2/3` times the number of homes that pay. -/
theorem sum_excess_sq_le (n : U → Fin 3 → ℕ) (hcyc : ∀ u d d', n u d ≤ n u d' + 1) :
    ∑ u, ∑ d, excess n u d ^ 2 ≤ 2 / 3 * ((univ.filter fun u => paid n u ≠ 0).card : ℝ) := by
  rw [Finset.card_filter, Nat.cast_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun u _ => ?_
  by_cases hp : paid n u = 0
  · have hz : ∀ d, n u d = 0 := fun d => (Finset.sum_eq_zero_iff.1 hp) d (Finset.mem_univ d)
    simp [excess, hz, hp]
  · rw [if_pos hp, Nat.cast_one, mul_one]
    have key := excess_sq_sum_le (fun d => (n u d : ℝ)) fun d d' =>
      (by exact_mod_cast hcyc u d d' : (n u d : ℝ) ≤ (n u d' : ℝ) + 1)
    simpa only [excess, paid, Nat.cast_sum] using key

/-- Cauchy-Schwarz over the doors of all working homes. -/
theorem sq_sum_doors_le (F G : U → Fin 3 → ℝ) :
    (∑ u, ∑ d, F u d * G u d) ^ 2 ≤ (∑ u, ∑ d, F u d ^ 2) * ∑ u, ∑ d, G u d ^ 2 := by
  rw [← Fintype.sum_prod_type', ← Fintype.sum_prod_type', ← Fintype.sum_prod_type']
  exact Finset.sum_mul_sq_le_sq_mul_sq _ _ _

/-- The energy of a function `φ` on homes and terminals: the weighted squared differences of `φ`
across the doors. On a reciprocal wiring this is one term per edge between working homes and one
per door to a terminal. -/
noncomputable def energy (dest : U → Fin 3 → U ⊕ B) (φ : U ⊕ B → ℝ) : ℝ :=
  ∑ u, ∑ d, doorWeight (dest u d) * (φ (dest u d) - φ (Sum.inl u)) ^ 2

variable [DecidableEq U] [DecidableEq B]

/-- The number of doors from the working home `u` to the working home `v`. -/
def doorCount (dest : U → Fin 3 → U ⊕ B) (u v : U) : ℕ :=
  (univ.filter fun d => dest u d = Sum.inl v).card

/-- A sum over the doors between working homes, written with the door counts. -/
theorem sum_working_doors (dest : U → Fin 3 → U ⊕ B) (F : U → U → ℝ) :
    ∑ u, ∑ d, Sum.elim (F u) (fun _ => (0 : ℝ)) (dest u d) =
      ∑ u, ∑ v, (doorCount dest u v : ℝ) * F u v := by
  refine Finset.sum_congr rfl fun u _ => ?_
  simp only [doorCount, Finset.card_filter, Nat.cast_sum, Nat.cast_ite, Nat.cast_one,
    Nat.cast_zero, Finset.sum_mul, ite_mul, one_mul, zero_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun d _ => ?_
  generalize dest u d = x
  cases x with
  | inl v => simp
  | inr b => simp

/-- **Reciprocity.** If between any two working homes there are as many doors in one direction
as in the other, a sum over the doors between working homes keeps its value when every door is
read backwards. -/
theorem sum_working_doors_swap (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (F : U → U → ℝ) :
    ∑ u, ∑ d, Sum.elim (F u) (fun _ => (0 : ℝ)) (dest u d) =
      ∑ u, ∑ d, Sum.elim (fun v => F v u) (fun _ => (0 : ℝ)) (dest u d) := by
  rw [sum_working_doors, sum_working_doors dest (fun u v => F v u), Finset.sum_comm]
  refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
  rw [hrecip]

/-- **The cross term vanishes.** On a reciprocal wiring, for a function `h` that is harmonic at
every working home and a function `ψ` that is zero at every terminal, the weighted sum over the
doors of the products of their differences is zero. -/
theorem energy_cross_eq_zero (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (ψ : U ⊕ B → ℝ)
    (hψ : ∀ b, ψ (Sum.inr b) = 0) :
    ∑ u, ∑ d, doorWeight (dest u d) * (h (dest u d) - h (Sum.inl u)) *
      (ψ (dest u d) - ψ (Sum.inl u)) = 0 := by
  have hterm : ∀ u d, doorWeight (dest u d) * (h (dest u d) - h (Sum.inl u)) *
      (ψ (dest u d) - ψ (Sum.inl u)) =
      Sum.elim
        (fun v => 1 / 2 * (h (Sum.inl v) - h (Sum.inl u)) * (ψ (Sum.inl v) + ψ (Sum.inl u)))
        (fun _ => (0 : ℝ)) (dest u d) - ψ (Sum.inl u) * (h (dest u d) - h (Sum.inl u)) := by
    intro u d
    generalize dest u d = x
    cases x with
    | inl v =>
      simp only [doorWeight, Sum.elim_inl]
      ring
    | inr b =>
      simp only [doorWeight, Sum.elim_inr, hψ]
      ring
  have hS : ∑ u, ∑ d, Sum.elim
      (fun v => 1 / 2 * (h (Sum.inl v) - h (Sum.inl u)) * (ψ (Sum.inl v) + ψ (Sum.inl u)))
      (fun _ => (0 : ℝ)) (dest u d) = 0 := by
    have hswap := sum_working_doors_swap dest hrecip
      (fun u v => 1 / 2 * (h (Sum.inl v) - h (Sum.inl u)) * (ψ (Sum.inl v) + ψ (Sum.inl u)))
    have hanti : ∀ (u : U) (x : U ⊕ B), Sum.elim
        (fun v => 1 / 2 * (h (Sum.inl u) - h (Sum.inl v)) * (ψ (Sum.inl u) + ψ (Sum.inl v)))
        (fun _ => (0 : ℝ)) x = -Sum.elim
        (fun v => 1 / 2 * (h (Sum.inl v) - h (Sum.inl u)) * (ψ (Sum.inl v) + ψ (Sum.inl u)))
        (fun _ => (0 : ℝ)) x := by
      intro u x
      cases x with
      | inl v =>
        simp only [Sum.elim_inl]
        ring
      | inr b => simp only [Sum.elim_inr, neg_zero]
    simp only [hanti, Finset.sum_neg_distrib] at hswap
    linarith
  simp only [hterm, Finset.sum_sub_distrib, hS, ← Finset.mul_sum,
    sum_door_diff_eq_zero dest h hharm, mul_zero, sub_zero]

/-- **Least energy.** On a reciprocal wiring, a function that is harmonic at every working home
has at most the energy of any function with the same terminal values. -/
theorem energy_le_of_boundary (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (φ : U ⊕ B → ℝ)
    (hφ : ∀ b, φ (Sum.inr b) = h (Sum.inr b)) : energy dest h ≤ energy dest φ := by
  have hcross := energy_cross_eq_zero dest hrecip h hharm (fun x => φ x - h x)
    (fun b => by simp only [hφ, sub_self])
  have hdiff : energy dest φ = energy dest h +
      2 * ∑ u, ∑ d, doorWeight (dest u d) * (h (dest u d) - h (Sum.inl u)) *
        ((φ (dest u d) - h (dest u d)) - (φ (Sum.inl u) - h (Sum.inl u))) +
      ∑ u, ∑ d, doorWeight (dest u d) *
        ((φ (dest u d) - h (dest u d)) - (φ (Sum.inl u) - h (Sum.inl u))) ^ 2 := by
    simp only [energy, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun d _ => ?_
    ring
  have hnn : 0 ≤ ∑ u, ∑ d, doorWeight (dest u d) *
      ((φ (dest u d) - h (dest u d)) - (φ (Sum.inl u) - h (Sum.inl u))) ^ 2 :=
    Finset.sum_nonneg fun u _ => Finset.sum_nonneg fun d _ =>
      mul_nonneg (doorWeight_nonneg _) (sq_nonneg _)
  rw [hcross, mul_zero, add_zero] at hdiff
  linarith

/-- The function that is one at the terminal `a` and zero at every working home and every other
terminal. -/
noncomputable def gateIndicator (a : B) : U ⊕ B → ℝ :=
  Sum.elim (fun _ => 0) (fun b => if b = a then 1 else 0)

/-- The number of doors that enter the terminal `a`. -/
def gateDoors (dest : U → Fin 3 → U ⊕ B) (a : B) : ℕ :=
  (univ.filter fun x : U × Fin 3 => dest x.1 x.2 = Sum.inr a).card

/-- The energy of the function that is one at the gate `a` is the number of doors that enter
`a`. -/
theorem energy_gateIndicator (dest : U → Fin 3 → U ⊕ B) (a : B) :
    energy dest (gateIndicator a) = gateDoors dest a := by
  rw [gateDoors, Finset.card_filter, Nat.cast_sum, Fintype.sum_prod_type, energy]
  refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun d _ => ?_
  dsimp only
  generalize dest u d = x
  cases x with
  | inl v => simp [gateIndicator, doorWeight]
  | inr b =>
    by_cases hb : b = a
    · simp [gateIndicator, doorWeight, hb]
    · simp [gateIndicator, doorWeight, hb]

/-- **Gradients at a trivalent gate.** On a reciprocal wiring, if `h` is harmonic at every
working home, one at the gate `a` and zero at every other terminal, and at most three doors
enter `a`, the squared differences of `h` across all departing doors sum to at most six. -/
theorem sum_sq_door_diff_le (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (a : B)
    (hgate : ∀ b, h (Sum.inr b) = if b = a then 1 else 0) (hdeg : gateDoors dest a ≤ 3) :
    ∑ u, ∑ d, (h (dest u d) - h (Sum.inl u)) ^ 2 ≤ 6 := by
  have hE : energy dest h ≤ 3 := by
    have hle := energy_le_of_boundary dest hrecip h hharm (gateIndicator a)
      (fun b => by simp [gateIndicator, hgate])
    rw [energy_gateIndicator] at hle
    have h3 : (gateDoors dest a : ℝ) ≤ 3 := by exact_mod_cast hdeg
    linarith
  have h2 : ∑ u, ∑ d, (h (dest u d) - h (Sum.inl u)) ^ 2 ≤ 2 * energy dest h := by
    rw [energy, Finset.mul_sum]
    refine Finset.sum_le_sum fun u _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun d _ => ?_
    have hw := doorWeight_ge_half (dest u d)
    have hs := sq_nonneg (h (dest u d) - h (Sum.inl u))
    nlinarith
  linarith

/-! ## The error term -/

/-- **The error term.** On a reciprocal wiring with at most three doors into the gate `a`, let `h`
be harmonic at every working home, one at `a` and zero at every other terminal. If the three door
counts of every home differ by at most one and at most `N` homes pay, the error term of the count
identity is at most `2 √N` in absolute value. -/
theorem count_error_le (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (a : B)
    (hgate : ∀ b, h (Sum.inr b) = if b = a then 1 else 0) (hdeg : gateDoors dest a ≤ 3)
    (n : U → Fin 3 → ℕ) (hcyc : ∀ u d d', n u d ≤ n u d' + 1) (N : ℕ)
    (hN : (univ.filter fun u => paid n u ≠ 0).card ≤ N) :
    |∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u))| ≤ 2 * Real.sqrt N := by
  have hcs := sq_sum_doors_le (excess n) (fun u d => h (dest u d) - h (Sum.inl u))
  have he := sum_excess_sq_le n hcyc
  have hg := sum_sq_door_diff_le dest hrecip h hharm a hgate hdeg
  have hNr : ((univ.filter fun u => paid n u ≠ 0).card : ℝ) ≤ N := by exact_mod_cast hN
  have hg0 : 0 ≤ ∑ u, ∑ d, (h (dest u d) - h (Sum.inl u)) ^ 2 :=
    Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hsq : (∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u))) ^ 2 ≤ 4 * N := by
    calc (∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u))) ^ 2
        ≤ (∑ u, ∑ d, excess n u d ^ 2) * ∑ u, ∑ d, (h (dest u d) - h (Sum.inl u)) ^ 2 := hcs
      _ ≤ (2 / 3 * N) * 6 := mul_le_mul (by linarith) hg hg0 (by positivity)
      _ = 4 * N := by ring
  calc |∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u))| ≤ Real.sqrt (4 * N) :=
        Real.abs_le_sqrt hsq
    _ = 2 * Real.sqrt N := by
        rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4), show (4 : ℝ) = 2 ^ 2 by norm_num,
          Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 2)]

/-! ## The count identity and the count lemma -/

variable [Fintype B]

/-- The payments that arrive at `x`, a working home or a terminal: the sum of the counts of the
doors whose destination is `x`. At a terminal this is its intake. -/
def received (dest : U → Fin 3 → U ⊕ B) (n : U → Fin 3 → ℕ) (x : U ⊕ B) : ℕ :=
  ∑ u, ∑ d, if dest u d = x then n u d else 0

/-- Summing a function of the destination over all payments gives the sum of the function
against the payments received. -/
theorem sum_payments_dest (dest : U → Fin 3 → U ⊕ B) (n : U → Fin 3 → ℕ) (φ : U ⊕ B → ℝ) :
    ∑ u, ∑ d, (n u d : ℝ) * φ (dest u d) = ∑ x, φ x * (received dest n x : ℝ) := by
  symm
  simp only [received, Nat.cast_sum, Nat.cast_ite, Nat.cast_zero, Finset.mul_sum, mul_ite,
    mul_zero]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun u _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [Finset.sum_ite_eq, if_pos (Finset.mem_univ _), mul_comm]

/-- **The count identity.** If stocks balance at every working home and `h` is harmonic at every
working home, then
`∑_b h(b) H_b - ∑_u f_u h(u) = ∑_{u,d} e_{ud} (h(v_{ud}) - h(u)) - ∑_u (s¹_u - s⁰_u) h(u)`,
where `H_b` is the intake of the terminal `b` and `e_{ud}` the excess of a door count. -/
theorem count_identity (dest : U → Fin 3 → U ⊕ B) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (n : U → Fin 3 → ℕ)
    (f s₀ s₁ : U → ℕ) (hbal : ∀ u, s₁ u + paid n u = s₀ u + f u + received dest n (Sum.inl u)) :
    ∑ b, h (Sum.inr b) * (received dest n (Sum.inr b) : ℝ) - ∑ u, (f u : ℝ) * h (Sum.inl u) =
      ∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u)) -
        ∑ u, ((s₁ u : ℝ) - s₀ u) * h (Sum.inl u) := by
  have hstep : ∀ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u)) =
      ∑ d, (n u d : ℝ) * (h (dest u d) - h (Sum.inl u)) := by
    intro u
    have hzero := sum_door_diff_eq_zero dest h hharm u
    calc ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u))
        = ∑ d, (n u d : ℝ) * (h (dest u d) - h (Sum.inl u)) -
            (paid n u : ℝ) / 3 * ∑ d, (h (dest u d) - h (Sum.inl u)) := by
          rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun d _ => ?_
          rw [excess]
          ring
      _ = ∑ d, (n u d : ℝ) * (h (dest u d) - h (Sum.inl u)) := by
          rw [hzero, mul_zero, sub_zero]
  have hsplit : ∑ u, ∑ d, (n u d : ℝ) * (h (dest u d) - h (Sum.inl u)) =
      ∑ u, h (Sum.inl u) * (received dest n (Sum.inl u) : ℝ) +
        ∑ b, h (Sum.inr b) * (received dest n (Sum.inr b) : ℝ) -
        ∑ u, (paid n u : ℝ) * h (Sum.inl u) := by
    rw [← Fintype.sum_sum_type (fun x => h x * (received dest n x : ℝ)), ← sum_payments_dest,
      ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun u _ => ?_
    rw [paid, Nat.cast_sum, Finset.sum_mul, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun d _ => ?_
    ring
  have hrecv : ∀ u, (received dest n (Sum.inl u) : ℝ) = s₁ u + paid n u - s₀ u - f u := by
    intro u
    have e := congrArg (fun k : ℕ => (k : ℝ)) (hbal u)
    push_cast at e
    linarith
  have hterm : ∑ u, (h (Sum.inl u) * (received dest n (Sum.inl u) : ℝ) -
      (paid n u : ℝ) * h (Sum.inl u) - ((s₁ u : ℝ) - s₀ u) * h (Sum.inl u) +
      (f u : ℝ) * h (Sum.inl u)) = 0 := by
    refine Finset.sum_eq_zero fun u _ => ?_
    rw [hrecv u]
    ring
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib] at hterm
  rw [show (∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u))) =
      ∑ u, ∑ d, (n u d : ℝ) * (h (dest u d) - h (Sum.inl u)) from
      Finset.sum_congr rfl fun u _ => hstep u, hsplit]
  linarith

/-- **The count identity at a gate.** If `h` is one at the gate `a` and zero at every other
terminal, the intake `H_a` of the gate satisfies identity (1) of the count lemma:
`H_a - ∑_u f_u h(u) = ∑_{u,d} e_{ud} (h(v_{ud}) - h(u)) - ∑_u (s¹_u - s⁰_u) h(u)`. -/
theorem count_identity_gate (dest : U → Fin 3 → U ⊕ B) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (a : B)
    (hgate : ∀ b, h (Sum.inr b) = if b = a then 1 else 0) (n : U → Fin 3 → ℕ)
    (f s₀ s₁ : U → ℕ) (hbal : ∀ u, s₁ u + paid n u = s₀ u + f u + received dest n (Sum.inl u)) :
    (received dest n (Sum.inr a) : ℝ) - ∑ u, (f u : ℝ) * h (Sum.inl u) =
      ∑ u, ∑ d, excess n u d * (h (dest u d) - h (Sum.inl u)) -
        ∑ u, ((s₁ u : ℝ) - s₀ u) * h (Sum.inl u) := by
  rw [← count_identity dest h hharm n f s₀ s₁ hbal]
  congr 1
  simp only [hgate, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, if_true]

/-- **The count lemma.** Under the hypotheses of `count_error_le`, if stocks balance at every
working home and the weighted stock `∑_u s_u h(u)` has the same value before the additions and at
the end, the intake of the gate differs from `∑_u f_u h(u)` by at most `2 √N`. -/
theorem gate_count_le (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (a : B)
    (hgate : ∀ b, h (Sum.inr b) = if b = a then 1 else 0) (hdeg : gateDoors dest a ≤ 3)
    (n : U → Fin 3 → ℕ) (hcyc : ∀ u d d', n u d ≤ n u d' + 1) (f s₀ s₁ : U → ℕ)
    (hbal : ∀ u, s₁ u + paid n u = s₀ u + f u + received dest n (Sum.inl u))
    (hstock : ∑ u, ((s₁ u : ℝ) - s₀ u) * h (Sum.inl u) = 0) (N : ℕ)
    (hN : (univ.filter fun u => paid n u ≠ 0).card ≤ N) :
    |(received dest n (Sum.inr a) : ℝ) - ∑ u, (f u : ℝ) * h (Sum.inl u)| ≤ 2 * Real.sqrt N := by
  rw [count_identity_gate dest h hharm a hgate n f s₀ s₁ hbal, hstock, sub_zero]
  exact count_error_le dest hrecip h hharm a hgate hdeg n hcyc N hN

/-- **The storage-corrected count.** Under the hypotheses of `count_error_le`, if stocks balance
at every working home, the intake of the gate minus `∑_u f_u h(u)`, corrected by the change of
the weighted stock, is at most `2 √N` in absolute value. -/
theorem storage_corrected_count_le (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (a : B)
    (hgate : ∀ b, h (Sum.inr b) = if b = a then 1 else 0) (hdeg : gateDoors dest a ≤ 3)
    (n : U → Fin 3 → ℕ) (hcyc : ∀ u d d', n u d ≤ n u d' + 1) (f s₀ s₁ : U → ℕ)
    (hbal : ∀ u, s₁ u + paid n u = s₀ u + f u + received dest n (Sum.inl u)) (N : ℕ)
    (hN : (univ.filter fun u => paid n u ≠ 0).card ≤ N) :
    |(received dest n (Sum.inr a) : ℝ) - ∑ u, (f u : ℝ) * h (Sum.inl u) +
      ∑ u, ((s₁ u : ℝ) - s₀ u) * h (Sum.inl u)| ≤ 2 * Real.sqrt N := by
  rw [count_identity_gate dest h hharm a hgate n f s₀ s₁ hbal, sub_add_cancel]
  exact count_error_le dest hrecip h hharm a hgate hdeg n hcyc N hN

/-- **The count lemma with at most `N` working homes.** The statement of `gate_count_le` with the
number of working homes in place of the number of paying homes. -/
theorem gate_count_le_of_card (dest : U → Fin 3 → U ⊕ B)
    (hrecip : ∀ u v, doorCount dest u v = doorCount dest v u) (h : U ⊕ B → ℝ)
    (hharm : ∀ u, 3 * h (Sum.inl u) = ∑ d, h (dest u d)) (a : B)
    (hgate : ∀ b, h (Sum.inr b) = if b = a then 1 else 0) (hdeg : gateDoors dest a ≤ 3)
    (n : U → Fin 3 → ℕ) (hcyc : ∀ u d d', n u d ≤ n u d' + 1) (f s₀ s₁ : U → ℕ)
    (hbal : ∀ u, s₁ u + paid n u = s₀ u + f u + received dest n (Sum.inl u))
    (hstock : ∑ u, ((s₁ u : ℝ) - s₀ u) * h (Sum.inl u) = 0) (N : ℕ)
    (hU : Fintype.card U ≤ N) :
    |(received dest n (Sum.inr a) : ℝ) - ∑ u, (f u : ℝ) * h (Sum.inl u)| ≤ 2 * Real.sqrt N :=
  gate_count_le dest hrecip h hharm a hgate hdeg n hcyc f s₀ s₁ hbal hstock N
    (le_trans (Finset.card_filter_le _ _) (by rw [Finset.card_univ]; exact hU))

end Doors

assert_no_sorry sq_diff_sum_le
assert_no_sorry excess_sq_sum_le
assert_no_sorry handCount_eq
assert_no_sorry handCount_le
assert_no_sorry sum_handCount
assert_no_sorry two_mul_sqrt_lt
assert_no_sorry sum_excess_sq_le
assert_no_sorry sq_sum_doors_le
assert_no_sorry sum_payments_dest
assert_no_sorry count_identity
assert_no_sorry count_identity_gate
assert_no_sorry sum_working_doors_swap
assert_no_sorry energy_cross_eq_zero
assert_no_sorry energy_le_of_boundary
assert_no_sorry energy_gateIndicator
assert_no_sorry sum_sq_door_diff_le
assert_no_sorry count_error_le
assert_no_sorry gate_count_le
assert_no_sorry storage_corrected_count_le
assert_no_sorry gate_count_le_of_card

#print axioms handCount_le
#print axioms two_mul_sqrt_lt
#print axioms count_identity
#print axioms count_identity_gate
#print axioms energy_le_of_boundary
#print axioms sum_sq_door_diff_le
#print axioms count_error_le
#print axioms gate_count_le
#print axioms storage_corrected_count_le
#print axioms gate_count_le_of_card

end OPH.GateCountBound
