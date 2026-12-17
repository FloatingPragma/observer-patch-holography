import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar identities used in the closed colour comparison.
The Haar projection and the physical calibration are hypotheses, not
inferences from these calculators. -/
namespace ReciprocalSeamV4.Returns

/-- The odd part of the retained probe marginal. Each argument is
one matrix element. The two even terms can be completely different. -/
theorem keep_all (idle quadratic left right : ℂ) :
    let f := fun (s : ℂ) =>
      (idle + quadratic + Complex.I * s * (left - right))/2
    (f 1 - f (-1))/2 = Complex.I * (left - right)/2 := by
  dsimp
  ring

/-- Sum over the two sides of a density operator for the earlier
face of an edge. Here c and s are the cosine and sine of its phase. -/
theorem two_sides (c s : ℂ) :
    Complex.I/2 * ((c - Complex.I*s) - (c + Complex.I*s)) = s := by
  ring_nf
  rw [Complex.I_sq]
  ring

/-- The shifted readings determine the cosine of the outgoing degree
times the advance h. Later rows contribute the common unknown weight k. -/
theorem recover_degree (k x d h : ℝ) :
    k * Real.sin (x + d*h) + k * Real.sin (x - d*h) =
    2 * (k * Real.sin x) * Real.cos (d*h) := by
  rw [Real.sin_add, Real.sin_sub]
  ring

/-- Two later-neighbour assignments with the same shifted ratio have
zero sine of their difference. Only phases in (0, pi) are used. -/
theorem ratio (x y a : ℝ)
    (same : Real.sin (x-a) * Real.sin y = Real.sin (y-a) * Real.sin x)
    (nonzero : Real.sin a ≠ 0) :
    Real.sin (x-y) = 0 := by
  have eq : Real.sin (x-y) * Real.sin a = 0 := by
    rw [Real.sin_sub]
    rw [Real.sin_sub, Real.sin_sub] at same
    linarith
  exact (mul_eq_zero.mp eq).resolve_right nonzero

/-- A pair of sectors gives the calibrated return probability after
the relative phase. The common phase is removed. -/
theorem pair_projection (p c s : ℝ) (circle : c^2 + s^2 = 1) :
    (p+(1-p)*c)^2+((1-p)*s)^2 = 1 - 2*p*(1-p)*(1-c) := by
  calc
    _ = 1 - 2*p*(1-p)*(1-c) + (1-p)^2*(c^2+s^2-1) := by ring
    _ = _ := by rw [circle]; ring

/-- A sphere with five drives, all sine factors equal to one. -/
theorem cube : ((1:ℚ) + (1/18)^5)/2 = 1889569/3779136 := by norm_num

/-- A bound on one random-resampling update. The neighbours have
mismatch at most w + e, where w = q^(distance-1). The comparison
weight of this site is q*w. The update probability is r. -/
theorem mismatch_step {ι : Type} (s : Finset ι) (c p : ι → ℝ)
    (q w e r old : ℝ)
    (hw : 0 ≤ w) (he : 0 ≤ e) (hr : 0 ≤ r) (hr' : r ≤ 1)
    (hc : ∀ j ∈ s, 0 ≤ c j) (row : ∑ j ∈ s, c j ≤ q)
    (near : ∀ j ∈ s, p j ≤ w + e) (site : old ≤ q*w + e) :
    (1-r)*old + r*(∑ j ∈ s, c j * p j) ≤
      q*w + (1-(1-q)*r)*e := by
  have hsum : (∑ j ∈ s, c j * p j) ≤ q*(w+e) := by
    calc
      _ ≤ ∑ j ∈ s, c j * (w+e) :=
        Finset.sum_le_sum (fun j hj => mul_le_mul_of_nonneg_left (near j hj) (hc j hj))
      _ = (∑ j ∈ s, c j) * (w+e) := by rw [Finset.sum_mul]
      _ ≤ _ := mul_le_mul_of_nonneg_right row (add_nonneg hw he)
  calc
    _ ≤ (1-r)*(q*w+e)+r*(q*(w+e)) :=
      add_le_add (mul_le_mul_of_nonneg_left site (sub_nonneg.mpr hr'))
        (mul_le_mul_of_nonneg_left hsum hr)
    _ = _ := by ring

/-- Rational part of the heat and conditional comparison estimates.
The exponential and logarithmic majorants are proved in the paper. -/
theorem heat_budget (a : ℝ) (ha : a ≤ 5/512) :
    (18:ℚ)/750 + (192/1500^2)/(1-6/1500) < 1/40 ∧
    2/39 + 2*4*7*a < 3/5 ∧ 2*(2/39) + 8*2*a < 2/7 := by
  refine ⟨by norm_num, ?_, ?_⟩ <;> linarith

assert_no_sorry mismatch_step
assert_no_sorry heat_budget
assert_no_sorry keep_all
assert_no_sorry two_sides
assert_no_sorry recover_degree
assert_no_sorry ratio
assert_no_sorry pair_projection
assert_no_sorry cube
end ReciprocalSeamV4.Returns
