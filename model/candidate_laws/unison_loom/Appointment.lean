import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Timing of a two-way exchange between a first and a last slot.
The contact identification, assigned chart, phase response and probability
enclosures are premises or separate computations. -/
namespace Loom.Appointment

/-- S and F are the start of the first home and end of the last home.
The reverse clock leaves at b and reaches the first home at a. -/
theorem window {S F a b p q u f : ℝ} (first : a-S ≤ p) (last : F-b ≤ q)
    (back : f ≤ a-b) (age : u ≤ F-S) : u+f ≤ p+q := by
  linarith

/-- Allow a bounded ratio between station times and the hand's
proper duration per unit coordinate time. -/
theorem ratio {u F S G N : ℝ} (nonneg : 0 ≤ N) (early : u ≤ N*(F-S))
    (late : F-S ≤ (2/3)*G) (long : 82/100 < u) : 123/100 < N*G := by
  linarith [mul_le_mul_of_nonneg_left late nonneg]

/-- The two short intervals of inertial homes have proper durations
p and q with relative Lorentz factor g. The norm of their sum bounds
the transported clock even before subtracting the reverse flight. -/
theorem boost {p q u g : ℝ} (p0 : 0 ≤ p) (q0 : 0 ≤ q) (g0 : 0 ≤ g)
    (hp : p ≤ 1/3) (hq : q ≤ 1/3)
    (bound : u^2 ≤ p^2+q^2+2*g*p*q) (long : 82/100 < u) :
    10129/5000 < g := by
  have a := mul_le_mul hp hq q0 (by norm_num)
  have c := mul_le_mul_of_nonneg_left a g0
  nlinarith [mul_self_le_mul_self p0 hp, mul_self_le_mul_self q0 hq]

/-- Clip Q to the permitted probability interval. An allowed Bernoulli
law with parameter p gives the sign score expectation at most one. -/
theorem score {p Q b : ℝ} (pos : 0 < b) (neg : b < 1)
    (clip : (p-b)*(Q-b) ≤ 0) :
    p*(Q/b)+(1-p)*((1-Q)/(1-b)) ≤ 1 := by
  have hb := sub_pos.mpr neg
  field_simp
  nlinarith

/-- Offsets count whole revolutions, and the loss on each exchanged
leg is one revolution. Elapsed times are measured in active periods.
a, j, i, m and n count writes, offsets, legs and extra windings. -/
theorem turns (a j i m n w : ℝ) (rate : (n+1/12)*w=1) :
    (n+1/12)*(a+w*(j-i)-m*w) = a/12+(n*a+j-i-m) := by
  linear_combination (j-i-m)*rate

/-- The positive radius permits the calibrated launch speed.
Write r for the chord divided by a full revolution time. -/
theorem flight {r : ℝ} (near : 1 < r) (far : r^2 < 3) :
    1 < (1+r^2)/2 ∧ (1+r^2)/2 < 2 ∧
    ((1+r^2)/2)^2-r^2 = ((1+r^2)/2-1)^2 := by
  refine ⟨by nlinarith,by linarith,by ring⟩

/-- Fixed launch speed v = 2r/(1+r^2), with reciprocal
Lorentz factor u = (r^2-1)/(r^2+1). -/
theorem speed (r : ℝ) :
    (2*r/(1+r^2))^2+((r^2-1)/(1+r^2))^2=1 ∧
    r*(2*r/(1+r^2))=1+(r^2-1)/(1+r^2) := by
  constructor <;> field_simp <;> ring

/-- The six measured slot mismatches in the hardest example.
All offsets cancel. A common window of w slots requires w ≤ 1/6. -/
theorem six {a b c d e f w : ℝ}
    (ab : a-b ≤ 1-2-w) (bc : b-c ≤ 1-1-w) (cd : c-d ≤ 1-w)
    (de : d-e ≤ 1-w) (ef : e-f ≤ 1-w) (fa : f-a ≤ 1-2-w) :
    w ≤ 1/6 := by linarith

assert_no_sorry window
assert_no_sorry ratio
assert_no_sorry boost
assert_no_sorry score
assert_no_sorry turns
assert_no_sorry flight
assert_no_sorry speed
assert_no_sorry six
end Loom.Appointment
