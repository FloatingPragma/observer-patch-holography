import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Exact charge balances on three closed preparations. The existence of
these preparations with common responses and no extra source is a premise.
Counts are integral. No discreteness or sign is imposed on a response. -/

namespace ReciprocalSeam.Hosts

/-- The first two hosts each have one double, the third has three.
There are q colour seats per double. Count the weak seats carrying u. -/
structure Balanced (u v c D S : ℝ) (q a b h : ℤ) : Prop where
  nonzero : D ≠ 0
  parent : D = u + v
  base : S = D + q*c
  colours : 0 ≤ q
  first_count : 0 ≤ a ∧ a ≤ 78-q
  second_count : 0 ≤ b ∧ b ≤ 77-q
  third_count : 0 ≤ h ∧ h ≤ 74-3*q
  first : S + a*u + (78-q-a)*v = 0
  second : S + b*u + (77-q-b)*v = 0
  third : 3*S + h*u + (74-3*q-h)*v = 0

/-- One response vanishes. The number m of whole weak responses in each
of the first two hosts remains free, and determines the residual S. -/
theorem general_hosts {u v c D S : ℝ} {q a b h : ℤ} (p : Balanced u v c D S q a b h) :
    ∃ m : ℤ, 0 ≤ m ∧ 3*m ≤ 74-3*q ∧ S = -(m : ℝ)*D ∧ (S = 0 ↔ m = 0) ∧
      ((v = 0 ∧ u = D ∧ a = m ∧ b = m ∧ h = 3*m) ∨
       (u = 0 ∧ v = D ∧ a = 78-q-m ∧ b = 77-q-m ∧ h = 74-3*q-3*m)) := by
  have diff : v + ((a : ℝ)-b)*(u-v) = 0 := by
    linear_combination p.first - p.second
  have gap : u-v ≠ 0 := by
    intro hz
    rw [hz, mul_zero, add_zero] at diff
    exact p.nonzero (by linarith only [diff, hz, p.parent])
  have cancel : ((h : ℝ)-3*b+157*(a-b))*(u-v) = 0 := by
    linear_combination p.third - 3*p.second + 157*diff
  have counts : h - 3*b + 157*(a-b) = 0 := by
    exact_mod_cast (mul_eq_zero.mp cancel).resolve_right gap
  have hb := p.second_count
  have hh := p.third_count
  have hq := p.colours
  have residual (m : ℤ) (hs : S = -(m : ℝ)*D) : S = 0 ↔ m = 0 := by
    simp [hs, mul_eq_zero, p.nonzero]
  rcases (show a = b ∨ a = b+1 by omega) with he | he
  · rw [he, sub_self, zero_mul, add_zero] at diff
    have hu : u = D := by linarith only [diff, p.parent]
    have hs : S = -(b : ℝ)*D := by
      have eq := p.second
      rw [hu, diff] at eq
      linarith only [eq]
    exact ⟨b, hb.1, by omega, hs, residual b hs,
      Or.inl ⟨diff, hu, he, rfl, by omega⟩⟩
  · have one : (a : ℝ)-b = 1 := by exact_mod_cast (show a-b = 1 by omega)
    rw [one] at diff
    have hu : u = 0 := by linarith only [diff]
    have hv : v = D := by linarith only [hu, p.parent]
    have hs : S = -((77-q-b : ℤ) : ℝ)*D := by
      have eq := p.second
      rw [hu, hv] at eq
      push_cast
      linarith only [eq]
    exact ⟨77-q-b, by omega, by omega, hs, residual (77-q-b) hs,
      Or.inr ⟨hu, hv, by omega, by omega, by omega⟩⟩

/-- The three-colour preparations leave 22 possible residuals per order. -/
theorem three_hosts {u v c D S : ℝ} {a b h : ℤ} (p : Balanced u v c D S 3 a b h) :
    ∃ m : ℤ, 0 ≤ m ∧ m ≤ 21 ∧ S = -(m : ℝ)*D ∧ (S = 0 ↔ m = 0) ∧
      ((v = 0 ∧ u = D ∧ a = m ∧ b = m ∧ h = 3*m) ∨
       (u = 0 ∧ v = D ∧ a = 75-m ∧ b = 74-m ∧ h = 65-3*m)) := by
  obtain ⟨m, lo, hi, hs, hz, cases⟩ := general_hosts p
  exact ⟨m, lo, by omega, hs, hz, cases⟩

/-- Every residual in the stated range occurs in the balance equations,
in either order. This is an algebraic witness, not an execution. -/
theorem attainable (D : ℝ) (hd : D ≠ 0) (m : ℤ) (lo : 0 ≤ m) (hi : m ≤ 21) :
    ∃ c : ℝ, Balanced D 0 c D (-(m : ℝ)*D) 3 m m (3*m) ∧
      Balanced 0 D c D (-(m : ℝ)*D) 3 (75-m) (74-m) (65-3*m) := by
  refine ⟨-((m : ℝ)+1)*D/3, ?_, ?_⟩
  all_goals
    refine ⟨hd, by simp, ?_, by omega, by omega, by omega, by omega, ?_, ?_, ?_⟩
    all_goals
      push_cast
      ring

/-- Even without fixed colour counts, equal weak responses cannot balance
both hosts. The 80 and 79 loads count each double twice. -/
theorem two_hosts_ne (u v c D : ℝ) (i j a b : ℤ) (hd : D ≠ 0) (parent : D = u+v)
    (hi : 0 ≤ i ∧ i < 80) (hj : 0 ≤ j ∧ j < 79)
    (first : D + i*c + a*u + (78-i-a)*v = 0)
    (second : D + j*c + b*u + (77-j-b)*v = 0) :
    u ≠ v := by
  intro same
  rw [← same] at first second
  have hu : u ≠ 0 := fun hz => hd (by linarith only [hz, parent, same])
  have x : 80*u + i*(c-u) = 0 := by linarith only [first, same, parent]
  have y : 79*u + j*(c-u) = 0 := by linarith only [second, same, parent]
  have eliminate : (79*(i : ℝ)-80*j)*u = 0 := by
    linear_combination (i : ℝ)*y - (j : ℝ)*x
  have coprime : 79*i - 80*j = 0 := by
    exact_mod_cast (mul_eq_zero.mp eliminate).resolve_right hu
  have both : i = 0 ∧ j = 0 := by
    constructor
    · clear hj
      omega
    · clear hi
      omega
  rw [both.1, Int.cast_zero, zero_mul, add_zero] at x
  exact hu (by linarith only [x])

assert_no_sorry general_hosts
assert_no_sorry three_hosts
assert_no_sorry attainable
assert_no_sorry two_hosts_ne

end ReciprocalSeam.Hosts
