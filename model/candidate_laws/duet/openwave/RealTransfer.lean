import Mathlib.Algebra.Algebra.Rat
import Mathlib.Algebra.GCDMonoid.IntegrallyClosed
import Mathlib.Algebra.GCDMonoid.Nat
import Mathlib.RingTheory.IntegralClosure.IntegrallyClosed
import Mathlib.Data.Real.Basic
import Mathlib.RingTheory.Polynomial.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

/-!
# Real transfers on a half-unit work grid

A finite history need not choose integer transfers. A common endpoint price
rule forces an odd multiple of every new reading to be integral over ℤ.
-/
set_option autoImplicit false

namespace Duet
open Polynomial

def Allowed (x : ℝ) : Prop := ∃ d : ℤ, Odd d ∧ IsIntegral ℤ ((d : ℝ) * x)

theorem int_mem (n : ℤ) : IsIntegral ℤ (n : ℝ) := by
  simpa using (isIntegral_algebraMap (A := ℝ) (x := n))

theorem whole (n : ℤ) : Allowed (n : ℝ) :=
  ⟨1, odd_one, by simpa using int_mem n⟩

variable {x y : ℝ}

theorem Allowed.mul (hx : Allowed x) (hy : Allowed y) : Allowed (x * y) := by
  obtain ⟨m, hm, a⟩ := hx
  obtain ⟨n, hn, b⟩ := hy
  refine ⟨m * n, hm.mul hn, ?_⟩
  rw [Int.cast_mul, show (m : ℝ) * n * (x * y) = (m * x) * (n * y) by ring]
  exact a.mul b

theorem Allowed.add (hx : Allowed x) (hy : Allowed y) : Allowed (x + y) := by
  obtain ⟨m, hm, a⟩ := hx
  obtain ⟨n, hn, b⟩ := hy
  refine ⟨m * n, hm.mul hn, ?_⟩
  rw [Int.cast_mul, show (m : ℝ) * n * (x + y) = n * (m * x) + m * (n * y) by ring]
  exact ((int_mem n).mul a).add ((int_mem m).mul b)

theorem Allowed.sub (hx : Allowed x) (hy : Allowed y) : Allowed (x - y) := by
  simpa [sub_eq_add_neg] using hx.add ((whole (-1)).mul hy)

private theorem monicRoot {a b z : ℝ} (ha : IsIntegral ℤ a) (hb : IsIntegral ℤ b)
    (eq : z ^ 2 + (a * z + b) = 0) : IsIntegral ℤ z := by
  let S := integralClosure ℤ ℝ
  let u : S := ⟨a, ha⟩
  let v : S := ⟨b, hb⟩
  apply isIntegral_trans (A := S)
  refine ⟨X ^ 2 + (C u * X + C v), monic_X_pow_add ?_, ?_⟩
  · apply lt_of_le_of_lt (degree_add_le _ _)
    apply max_lt
    · exact lt_of_le_of_lt (degree_C_mul_X_le _) (by norm_num)
    · exact lt_of_le_of_lt degree_C_le (by norm_num)
  · change aeval z (X ^ 2 + (C u * X + C v)) = 0
    simpa [u, v] using eq

theorem newRoot {b c f : ℝ} (hb : Allowed b) (hc : Allowed c)
    (h : 3 * f ^ 2 + b * f + c = 0) : Allowed f := by
  obtain ⟨m, hm, a⟩ := hb
  obtain ⟨n, hn, d⟩ := hc
  refine ⟨3 * m * n, (show Odd (3 : ℤ) from ⟨1, rfl⟩).mul hm |>.mul hn, ?_⟩
  apply monicRoot (a.mul (int_mem n)) (d.mul (int_mem (3 * m * m * n)))
  push_cast
  linear_combination 3 * (m : ℝ)^2 * (n : ℝ)^2 * h

/-- The incoming price carries deviation r. The local deviation q and
the edge reading x both change by f. -/
theorem contact {q r f : ℝ} (hq : Allowed q) (hr : Allowed r) (hx : Allowed x)
    (units : ℤ)
    (paid : 2 * ((q + f)^2 - r^2) + ((x + f)^2 - x^2) = (units : ℝ)) :
    Allowed f ∧ Allowed (q + f) ∧ Allowed (x + f) := by
  have two : Allowed 2 := by simpa using whole 2
  have four : Allowed 4 := by simpa using whole 4
  have hf := newRoot (f := f) ((four.mul hq).add (two.mul hx))
    ((two.mul ((hq.mul hq).sub (hr.mul hr))).sub (whole units)) (by
      linear_combination paid)
  exact ⟨hf, hq.add hf, hx.add hf⟩

theorem aggregate (xs : List ℝ) (h : ∀ x ∈ xs, Allowed x) : Allowed xs.sum := by
  induction xs with
  | nil => simpa using whole 0
  | cons v vs ih =>
    simp only [List.sum_cons]
    exact (h v (by simp)).add (ih fun w hw => h w (by simp [hw]))

theorem whole_of_twice (h : Allowed x) (k : ℤ) (hk : 2*x = (k : ℝ)) :
    ∃ n : ℤ, x = (n : ℝ) := by
  obtain ⟨d, ⟨m, hm⟩, hd⟩ := h
  have hx : IsIntegral ℤ x := by
    rw [show x = (d : ℝ)*x - ((m*k : ℤ) : ℝ) by
      rw [hm]
      push_cast
      linear_combination -(m : ℝ) * hk]
    exact hd.sub (int_mem _)
  have hq : IsIntegral ℤ ((k : ℚ)/2) := by
    apply (isIntegral_algebraMap_iff (R := ℤ) (algebraMap ℚ ℝ).injective).mp
    rw [show algebraMap ℚ ℝ ((k : ℚ)/2) = x by
      simp only [map_div₀, map_intCast, map_ofNat]
      linear_combination -hk / 2]
    exact hx
  letI : IsIntegrallyClosed ℤ := GCDMonoid.toIsIntegrallyClosed
  obtain ⟨n, hn⟩ := IsIntegrallyClosed.isIntegral_iff.mp hq
  refine ⟨n, ?_⟩
  have he : (n : ℚ) * 2 = k := by
    simpa using (eq_div_iff (by norm_num : (2 : ℚ) ≠ 0)).mp hn
  have he' : (n : ℝ) * 2 = k := by exact_mod_cast he
  linear_combination (hk - he') / 2

theorem no_half (h : Allowed x) : 2*x ≠ 1 := by
  intro eq
  obtain ⟨n, hn⟩ := whole_of_twice h 1 (by simpa using eq)
  rw [hn] at eq
  have : 2*n = 1 := by exact_mod_cast eq
  omega

/-- An over-approximation of all finite histories, permitting either root at
every step. Sums and differences include local updates, opposite orientations,
unit face writes and unions of regions. No integrality premise on f. -/
inductive Reading : ℝ → Prop where
  | initial (n : ℤ) : Reading (n : ℝ)
  | plus {a b : ℝ} : Reading a → Reading b → Reading (a + b)
  | minus {a b : ℝ} : Reading a → Reading b → Reading (a - b)
  | gain {q r e f : ℝ} (n : ℤ) : Reading q → Reading r → Reading e →
      2 * ((q + f)^2 - r^2) + ((e + f)^2 - e^2) = (n : ℝ) → Reading f

theorem invariant (h : Reading x) : Allowed x := by
  induction h with
  | initial n => exact whole n
  | plus _ _ ha hb => exact ha.add hb
  | minus _ _ ha hb => exact ha.sub hb
  | gain n _ _ _ paid hq hr he => exact (contact hq hr he n paid).1

theorem no_regional_half (xs : List ℝ) (h : ∀ v ∈ xs, Reading v) :
    2 * xs.sum ≠ 1 :=
  no_half (aggregate xs fun v hv => invariant (h v hv))

/-- A calibrated unit crossing, oriented so the previous reading is x.
Its endpoint spends w half units. -/
theorem probed_whole (h : Reading x) (w : ℤ) (meter : (x + 1)^2 - x^2 = (w : ℝ)) :
    ∃ n : ℤ, x = (n : ℝ) := by
  apply whole_of_twice (invariant h) (w - 1)
  push_cast
  linear_combination meter

/-- Compare an intact carrier on a fresh edge and an equally oriented
unit trail. Only its two isolated edge bills need be resolved. -/
theorem mobile_whole (h : Reading x) (a b : ℤ)
    (blank : x^2 = (a : ℝ)) (written : (1 + x)^2 - 1 = (b : ℝ)) :
    ∃ n : ℤ, x = (n : ℝ) := by
  apply whole_of_twice (invariant h) (b - a)
  push_cast
  linear_combination written - blank

/-- Both parts of a unit can cross fresh edges intact only if each is whole. -/
theorem separated_parts (h : Reading x) (a b : ℤ)
    (first : x^2 = (a : ℝ)) (second : (1 - x)^2 = (b : ℝ)) :
    ∃ n : ℤ, x = (n : ℝ) ∧ 1 - x = ((1 - n : ℤ) : ℝ) := by
  have twice : 2*x = ((1 + a - b : ℤ) : ℝ) := by
    push_cast
    linear_combination first - second
  obtain ⟨n, hn⟩ := whole_of_twice (invariant h) _ twice
  exact ⟨n, hn, by simp [hn]⟩

end Duet
