import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A sign test for the central second variation of the loop potential.
The inputs are limits on ideal trace sums from one observer's records.
A detector's raw noisy trace need not obey the unitary bounds. Realizing
a chosen endpoint difference by a path is a separate incidence check.
The two signs of curvature may be witnessed on different writes. -/

namespace Shuttle.Circulation.Curvature

open Finset Real

/-- Normalized curvature from the real triplet and doublet traces. -/
noncomputable def k (a b : ℝ) : ℝ := (2/15)*a + (3/10)*b

theorem rangeK (a b : ℝ) (triplet : |a| ≤ 3) (doublet : |b| ≤ 2) :
    |k a b| ≤ 1 := by
  unfold k
  rw [abs_le] at triplet doublet ⊢
  constructor <;> linarith

/-- Real part of the trace (a + i b) multiplied by exp(i ω x). -/
noncomputable def turn (a b ω x : ℝ) : ℝ := a*cos (ω*x) - b*sin (ω*x)

theorem slope (a b ω x : ℝ) :
    HasDerivAt (turn a b ω) (turn (-b*ω) (a*ω) ω x) x := by
  have h : HasDerivAt (fun t => ω*t) ω x := by
    simpa using (hasDerivAt_id' x).const_mul ω
  convert (h.cos.const_mul a).sub (h.sin.const_mul b) using 1
  unfold turn
  ring

/-- The magnetic potential on one ring under a central phase x.
m is its degree. a,b are the real traces, c,d the imaginary traces. -/
noncomputable def potential (a b c d m x : ℝ) : ℝ :=
  (6/m) * (1 - (turn a c (1/3) x + turn b d (-1/2) x) / 5)

theorem variation (a b c d m : ℝ) :
    deriv (deriv (potential a b c d m)) 0 = k a b / m := by
  have first : deriv (potential a b c d m) = fun x =>
      (6/m) * (-(turn (-c*(1/3)) (a*(1/3)) (1/3) x +
        turn (-d*(-1/2)) (b*(-1/2)) (-1/2) x) / 5) := by
    funext x
    have h := (((((slope a c (1/3) x).add (slope b d (-1/2) x)).div_const 5
      ).const_sub 1).const_mul (6/m)).deriv
    unfold potential
    simpa only [Pi.add_apply, neg_div] using h
  rw [first]
  have h := ((((slope (-c*(1/3)) (a*(1/3)) (1/3) 0).add
    (slope (-d*(-1/2)) (b*(-1/2)) (-1/2) 0)).neg.div_const 5).const_mul (6/m)).deriv
  simp only [Pi.neg_apply, Pi.add_apply] at h
  rw [h]
  simp only [k, turn, mul_zero, cos_zero, sin_zero]
  ring

theorem minus (x : ℝ) (bound : |x| ≤ 1) :
    x^2-x ≤ if x < 0 then 2 else 0 := by
  rw [abs_le] at bound
  split
  · nlinarith [sq_le_sq' bound.1 bound.2]
  · nlinarith

theorem plus (x : ℝ) (bound : |x| ≤ 1) :
    x^2+x ≤ if 0 < x then 2 else 0 := by
  simpa using minus (-x) (by simpa using bound)

variable {T H : Type*}

/-- A strict limit above twice the number of sampled writes forces two
negative corners on at least one write. It does not locate the pair. -/
theorem negative (times : Finset T) (corners : Finset H) (x : T → H → ℝ)
    (bounded : ∀ t ∈ times, ∀ i ∈ corners, |x t i| ≤ 1)
    (signal : 2*(times.card : ℝ) <
      (∑ t ∈ times, ∑ i ∈ corners, (x t i)^2) - ∑ t ∈ times, ∑ i ∈ corners, x t i) :
    ∃ t ∈ times, ∃ a ∈ corners, ∃ b ∈ corners, a ≠ b ∧ x t a < 0 ∧ x t b < 0 := by
  by_contra none
  have each (t : T) (ht : t ∈ times) :
      (∑ i ∈ corners, (x t i)^2) - (∑ i ∈ corners, x t i) ≤ 2 := by
    have small : (corners.filter fun i => x t i < 0).card ≤ 1 := by
      apply card_le_one.mpr
      intro i hi j hj
      obtain ⟨a, u⟩ := mem_filter.mp hi
      obtain ⟨b, v⟩ := mem_filter.mp hj
      exact by_contra fun h => none ⟨t, ht, i, a, j, b, h, u, v⟩
    have h := sum_le_sum (s := corners) fun i hi => minus _ (bounded t ht i hi)
    rw [sum_sub_distrib, ← sum_filter, sum_const, nsmul_eq_mul] at h
    have count : ((corners.filter fun i => x t i < 0).card : ℝ) ≤ 1 := by
      exact_mod_cast small
    linarith
  have h := sum_le_sum each
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul] at h
  linarith

theorem positive (times : Finset T) (corners : Finset H) (x : T → H → ℝ)
    (bounded : ∀ t ∈ times, ∀ i ∈ corners, |x t i| ≤ 1)
    (signal : 2*(times.card : ℝ) <
      (∑ t ∈ times, ∑ i ∈ corners, (x t i)^2) + ∑ t ∈ times, ∑ i ∈ corners, x t i) :
    ∃ t ∈ times, ∃ a ∈ corners, ∃ b ∈ corners, a ≠ b ∧ 0 < x t a ∧ 0 < x t b := by
  have h := negative times corners (fun t i => -x t i)
    (fun t ht i hi => by simpa using bounded t ht i hi)
    (by simpa [sum_neg_distrib] using signal)
  simpa using h

/-- A realizable endpoint direction has just two nonzero entries.
Either orientation yields the same quadratic form. -/
theorem endpoints [DecidableEq H] (corners : Finset H) (w x : H → ℝ)
    (a b : H) (ha : a ∈ corners) (hb : b ∈ corners) (distinct : a ≠ b) :
    (∑ i ∈ corners, w i * x i * ((if i = a then 1 else 0) -
      (if i = b then 1 else 0))^2) = w a*x a + w b*x b := by
  have point (i : H) :
      w i * x i * ((if i = a then 1 else 0) - (if i = b then 1 else 0))^2 =
      (if i = a then w a*x a else 0) + (if i = b then w b*x b else 0) := by
    by_cases ia : i = a
    · simp [ia, distinct]
    by_cases ib : i = b
    · simp [ib, distinct.symm]
    simp [ia, ib]
  simp_rw [point, sum_add_distrib]
  simp [ha, hb]

theorem negativeDirection [DecidableEq H] (corners : Finset H) (w x : H → ℝ)
    (a b : H) (ha : a ∈ corners) (hb : b ∈ corners) (distinct : a ≠ b)
    (weights : ∀ i ∈ corners, 0 < w i) (left : x a < 0) (right : x b < 0) :
    (∑ i ∈ corners, w i * x i * ((if i = a then 1 else 0) -
      (if i = b then 1 else 0))^2) < 0 := by
  rw [endpoints corners w x a b ha hb distinct]
  exact add_neg (mul_neg_of_pos_of_neg (weights a ha) left)
    (mul_neg_of_pos_of_neg (weights b hb) right)

/-- On one 642-corner write a single sufficiently negative curvature
suffices. Distribute the compensating central variation equally over
the other 641 corners. No lower bound on their curvature is needed. -/
theorem singleGap (corners : Finset H) (w x : H → ℝ) (a : H)
    (size : corners.card = 642) (ha : a ∈ corners)
    (weights : ∀ i ∈ corners, 1/6 ≤ w i ∧ w i ≤ 1/5)
    (bounded : ∀ i ∈ corners, x i ≤ 1) (dip : x a < -1/500) :
    ∃ v : H → ℝ, (∑ i ∈ corners, v i) = 0 ∧
      (∑ i ∈ corners, w i * x i * (v i)^2) <
        -(41/1926000)*(∑ i ∈ corners, (v i)^2) := by
  classical
  let v (i : H) : ℝ := if i = a then 641 else -1
  have rest : (corners.erase a).card = 641 := by rw [card_erase_of_mem ha, size]
  have chosen : v a = 641 := if_pos rfl
  have other (i : H) (hi : i ∈ corners.erase a) : v i = -1 :=
    if_neg (mem_erase.mp hi).1
  refine ⟨v, ?_, ?_⟩
  · rw [← sum_erase_add _ _ ha, sum_congr rfl other, sum_const, rest, nsmul_eq_mul, chosen]
    norm_num
  · have one (i : H) (hi : i ∈ corners.erase a) :
        w i * x i * (v i)^2 ≤ 1/5 := by
      have mem := (mem_erase.mp hi).2
      obtain ⟨low, high⟩ := weights i mem
      rw [other i hi]
      linarith [mul_le_mul_of_nonneg_left (bounded i mem) (show 0 ≤ w i by linarith)]
    have total := sum_le_sum one
    rw [sum_const, rest, nsmul_eq_mul] at total
    have weight := (weights a ha).1
    have loss := mul_lt_mul_of_pos_left dip (show 0 < w a by linarith)
    have normSq : (∑ i ∈ corners, (v i)^2) = 411522 := by
      rw [← sum_erase_add _ _ ha, chosen]
      have unit (i : H) (hi : i ∈ corners.erase a) : (v i)^2 = (1:ℝ) := by
        rw [other i hi]
        norm_num
      rw [sum_congr rfl unit, sum_const, rest]
      norm_num
    rw [normSq, ← sum_erase_add _ _ ha, chosen]
    norm_num only [Nat.cast_ofNat] at total
    linarith

/-- Any nonnegative second variation in the calibrated central directions
misses the target by a uniform amount on at least one such direction.
The response need not be local or correspond to a fixed spatial chart. -/
theorem positiveGap (corners : Finset H) (w x : H → ℝ) (a : H)
    (size : corners.card = 642) (ha : a ∈ corners)
    (weights : ∀ i ∈ corners, 1/6 ≤ w i ∧ w i ≤ 1/5)
    (bounded : ∀ i ∈ corners, x i ≤ 1) (dip : x a < -1/500)
    (response : (H → ℝ) → ℝ)
    (nonneg : ∀ v, (∑ i ∈ corners, v i) = 0 → 0 ≤ response v) :
    ∃ v : H → ℝ, (∑ i ∈ corners, v i) = 0 ∧
      (41/1926000)*(∑ i ∈ corners, (v i)^2) <
        response v - ∑ i ∈ corners, w i * x i * (v i)^2 := by
  obtain ⟨v, h, q⟩ := singleGap corners w x a size ha weights bounded dip
  exact ⟨v, h, by linarith [nonneg v h]⟩

theorem singleCorner (corners : Finset H) (w x : H → ℝ) (a : H)
    (size : corners.card = 642) (ha : a ∈ corners)
    (weights : ∀ i ∈ corners, 1/6 ≤ w i ∧ w i ≤ 1/5)
    (bounded : ∀ i ∈ corners, x i ≤ 1) (dip : x a < -1/500) :
    ∃ v : H → ℝ, (∑ i ∈ corners, v i) = 0 ∧
      (∑ i ∈ corners, w i * x i * (v i)^2) < 0 := by
  obtain ⟨v, h, q⟩ := singleGap corners w x a size ha weights bounded dip
  have pos : 0 ≤ ∑ i ∈ corners, (v i)^2 := sum_nonneg fun i _ => sq_nonneg _
  exact ⟨v, h, by linarith⟩

assert_no_sorry singleGap
assert_no_sorry positiveGap
#print axioms positiveGap

assert_no_sorry singleCorner
#print axioms singleCorner
assert_no_sorry rangeK
assert_no_sorry variation
assert_no_sorry minus
assert_no_sorry plus
assert_no_sorry negative
assert_no_sorry positive
assert_no_sorry endpoints
assert_no_sorry negativeDirection
#print axioms variation
#print axioms negative
#print axioms positive
#print axioms negativeDirection

end Shuttle.Circulation.Curvature
