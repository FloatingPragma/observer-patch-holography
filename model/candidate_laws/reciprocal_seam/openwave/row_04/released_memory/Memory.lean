import Mathlib.Analysis.Complex.Exponential
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Finite inequalities for an intact address echo. The chart interval,
    echo calibration, positive oscillator weights and release reachability
    have to be established separately. -/

namespace ReciprocalSeam.OW04.Memory

/-- The chord bounds the factor 1 / sin φ in terms of the eigenvalue x. -/
theorem chord (x u : ℝ) (lo : 1 ≤ x) (hi : x ≤ 9)
    (freq : x * (36 - x) * u^2 = 324) : u ≤ 7/2 - x/4 := by
  have a : 0 ≤ (x - 1) * (9 - x) := mul_nonneg (by linarith) (by linarith)
  have b : 0 ≤ x^2 - 54*x + 655 := by nlinarith [sq_nonneg x]
  have e : 5184 ≤ x * (36-x) * (14-x)^2 := by
    linarith [mul_nonneg a b]
  have c : 0 < x * (36 - x) := mul_pos (by linarith) (by linarith)
  have f : (4*u)^2 ≤ (14-x)^2 := by
    apply le_of_mul_le_mul_left _ c
    linarith
  nlinarith

/-- The first-wait factor tan(φ/2) is bounded below by the second chord. -/
theorem first (x u : ℝ) (lo : 1 ≤ x) (hi : x ≤ 9) (hu : 0 ≤ u)
    (freq : (36 - x) * u^2 = x) : 7/60 + x/20 ≤ u := by
  have a : 0 ≤ (x - 1) * (9 - x) := mul_nonneg (by linarith) (by linarith)
  have b : 0 ≤ 192 - 9*x := by linarith
  have e : (36-x) * (7+3*x)^2 ≤ 3600*x := by
    linarith [mul_nonneg a b]
  have f : (7+3*x)^2 ≤ (60*u)^2 := by
    apply le_of_mul_le_mul_left _ (show 0 < 36-x by linarith)
    linarith
  nlinarith

/-- The nonnegative loss sum over all modes is no greater than twice
the total weight. This conclusion does not depend on a final wait. -/
theorem loss_sum {ι : Type*} (s : Finset ι) (g c : ι → ℝ)
    (hg : ∀ i ∈ s, 0 ≤ g i) (hc : ∀ i ∈ s, -1 ≤ c i) :
    ∑ i ∈ s, g i * (1 - c i) ≤ 2 * ∑ i ∈ s, g i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i h => by nlinarith [hg i h, hc i h]

/-- A first-record visibility lower bound v gives a floor for every
phase-aligned return, assuming the separately checked moment ratio R. -/
theorem retention (v R L G loss : ℝ) (hv : 0 < v) (hr : 0 ≤ R)
    (initial : v ≤ Real.exp (-L)) (moments : G ≤ R * L)
    (later : loss ≤ 2 * G) :
    1 - R * ((1-v)/v) ≤ (1 + Real.exp (-loss))/2 := by
  have limit : L ≤ (1-v)/v := by
    have t := mul_le_mul_of_nonneg_right initial (Real.exp_pos L).le
    rw [Real.exp_neg, inv_mul_cancel₀ (Real.exp_pos L).ne'] at t
    apply (le_div_iff₀ hv).2
    nlinarith [mul_le_mul_of_nonneg_left (Real.add_one_le_exp L) hv.le]
  have h := mul_le_mul_of_nonneg_left limit hr
  linarith [Real.add_one_le_exp (-loss)]

/-- A measure-then-prepare device has at most unit Bloch dot product
on each branch, including a rotation made from a classical message. -/
theorem classical (x y z u v w : ℝ) (a : x^2 + y^2 + z^2 ≤ 1)
    (b : u^2 + v^2 + w^2 ≤ 1) : x*u + y*v + z*w ≤ 1 := by
  nlinarith [sq_nonneg (x-u), sq_nonneg (y-v), sq_nonneg (z-w)]

end ReciprocalSeam.OW04.Memory
