import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparison after the radial integral estimates.
The area map, rest balance and time-of-flight interpretation are
separate hypotheses of the observer experiment. -/

namespace ReciprocalSeam.PairedShells

/-- I is normalized by the difference of squared radii.
The positive transfer factor J is bounded using 0.9 ≤ dr/dℓ ≤ 1. -/
theorem mass_increment (I J dh : ℝ)
    (lo : 0.02992/2 - 0.000019/1.8 - 0.0001 ≤ I)
    (eq : I = J * dh) (pos : 0 < J) (clip : J ≤ 1/(4*0.9^3)) :
    0.0433 < dh := by
  by_contra! h
  have a := mul_le_mul_of_nonneg_left h pos.le
  linarith only [a, clip, lo, eq]

/-- N is the cross difference of the squared lapse ratios, times
the second inner radius. P is their common positive denominator
times the same radius. Z is the ratio of the two clock ratios. -/
theorem clock_increment (L P N Z : ℝ) (hL : 0 < L) (hL' : L ≤ 1)
    (pos : 0 < P) (unit : P ≤ 1) (forward : 0 ≤ Z)
    (comparison : P * (Z^2-1) = N)
    (bound : L * (0.0433*(0.81*(1-0.000019)/2 - 0.01*1.03) -
        0.19*(0.015+0.006) - 0.01*0.000019) ≤ N) :
    1 + 0.0064*L < Z := by
  have aux : 0 < N := by linarith only [bound,hL]
  have raised : 0 < Z^2-1 := by
    by_contra! h
    linarith only [comparison, aux, mul_nonpos_of_nonneg_of_nonpos pos.le h]
  have lhs : N ≤ Z^2-1 := by
    rw [←comparison]
    exact mul_le_of_le_one_left raised.le unit
  by_contra! h
  have sq := mul_self_le_mul_self forward h
  nlinarith only [bound,lhs,hL,sq,mul_le_mul_of_nonneg_left hL' hL.le]

/-- No single fixed positive shell fraction passes every window.
D represents a finite separation in continuing records. -/
theorem clock_conflict (L D Z : ℝ)
    (long : 1024 ≤ D) (resolve : 627 < D*L)
    (prediction : 1 + 0.0064*L < Z)
    (timing : Z ≤ ((D+1)/(D-1))^2) : False := by
  have d : 0 < D := by linarith
  have window : ((D+1)/(D-1))^2 < 1 + 4.01 / D := by
    have h : 0 < D-1 := by linarith
    field_simp
    nlinarith [mul_le_mul_of_nonneg_right long d.le]
  have gap : 4.01 / D < 0.0064 * L := by
    rw [div_lt_iff₀ d]
    linarith only [resolve]
  linarith only [timing,prediction,window,gap]

/-- Work backwards from the clock inequality, without volume matching.
VA, VB and the endpoint contribution E use the common volume unit
4π R³ L. The inequality on the numerator is for the zero-offset case
after division by y. It is needed only for a positive mass contrast. -/
theorem contraction (Z P J dh VA VB E : ℝ)
    (tick : 0 ≤ Z) (cap : Z ≤ 1.0024)
    (pos : 0 ≤ P) (unit : P ≤ 1)
    (clock : 0 < dh →
      dh * (0.81*(1/0.578-1) - 0.01*1.01^2)
        - 0.01*(0.578*0.19) - 0.0001*(0.578*0.19/0.5779^2 + 0.02)
          ≤ P*(Z^2-1))
    (kernel : 0 ≤ J) (clip : J ≤ 1/(4*0.9^3))
    (endpoints : 0.02992/2 - 0.000019/1.8 ≤ E)
    (shell : VA - VB = E - J*dh)
    (size : VA ≤ (1.01^3 - 0.5779^3)/(2.7*(1-0.578^2))) :
    VB < 0.9755 * VA := by
  have limit : dh ≤ 0.01022 := by
    by_contra! h
    have a := clock (by linarith only [h])
    have b := mul_le_mul_of_nonneg_left (mul_self_le_mul_self tick cap) pos
    nlinarith only [a,b,unit,h]
  have coeff := mul_le_mul_of_nonneg_left limit kernel
  linarith only [coeff,clip,endpoints,shell,size]

assert_no_sorry contraction
#print axioms contraction
assert_no_sorry mass_increment
assert_no_sorry clock_increment
assert_no_sorry clock_conflict
#print axioms clock_conflict
end ReciprocalSeam.PairedShells
