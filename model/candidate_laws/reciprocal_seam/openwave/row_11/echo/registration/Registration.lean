import Mathlib.RingTheory.Algebraic.Defs
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

/-!
The reading equations and the whole-turn test. The last theorem takes the
transcendence of the scaled cosine as input (Lindemann's theorem).
-/
namespace ReciprocalSeam.Registration

open Polynomial

/-- A nonconstant pilot of nonnegative frequencies has an invertible circulant. -/
theorem pilot_det {a b c : ℝ} (h : a+b+c=1) (hab : b < a) :
    0 < a^3 + b^3 + c^3 - 3*a*b*c := by
  have hp : 0 < (a-b)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr (ne_of_gt hab))
  have e : 2*(a^3 + b^3 + c^3 - 3*a*b*c) =
      (a+b+c)*((a-b)^2 + (a-c)^2 + (b-c)^2) := by ring
  rw [h] at e
  nlinarith [sq_nonneg (a-c), sq_nonneg (b-c)]

/-- Put s = √2 cos δ, t = √6 sin δ. Six times the rates are the three squares.
Any whole-turn fit gives an integer relation between their two gaps. -/
theorem whole_turns {s t : ℝ} (hs : Transcendental ℤ s) (ht : t^2=6-3*s^2)
    (m n : ℤ) (hm : m ≠ 0) :
    (n:ℝ)*((1-s/2-t/2)^2 - (1-s/2+t/2)^2) ≠
    (m:ℝ)*((1+s)^2 - (1-s/2+t/2)^2) := by
  intro h
  have rel : (2*(n:ℝ)-m)*(s-2)*t = 3*(m:ℝ)*(s^2+2*s-1) := by
    linear_combination 2*h - (m:ℝ)/2*ht
  let p : ℤ[X] := (2*(n:ℤ[X])-(m:ℤ[X]))^2 * (X-2)^2 * (6-3*X^2)
                    - 9*(m:ℤ[X])^2*(X^2+2*X-1)^2
  have vanish : aeval s p = 0 := by
    simp only [p, map_intCast, map_pow, map_sub, map_mul, map_add,
      map_ofNat, map_one, aeval_X]
    rw [← ht]
    linear_combination ((2*(n:ℝ)-m)*(s-2)*t + 3*(m:ℝ)*(s^2+2*s-1))*rel
  have zero := (transcendental_iff.mp hs) p vanish
  have bad := congrArg (fun f : ℤ[X] => f.eval 2) zero
  have hm' : (m:ℤ) ≠ 0 := hm
  have absurd : 9*(m:ℤ)^2*(2^2+2*2-1)^2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero _ hm')) (by norm_num)
  apply absurd
  simpa [p] using bad

end ReciprocalSeam.Registration
