import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Fix one sign measurement and all its known settings. On an orthonormal
pair of code letters let a,b be the overlaps with the unit plus ray.
For coordinates x,y the plus amplitude is a*x + b*y. Its conditional
post-read ray is fixed whenever this amplitude is nonzero. A decoder
of that branch with no other input must give a single output ray.

These statements concern exact transmission of an unknown coherent
superposition through every possible branch. They allow a code on
which plus never occurs, recovery with extra information, or a task
that asks for only a classical label. Frame bounds are hypotheses.
-/

namespace Shuttle.HandTest.RankOne

open Finset
open scoped ComplexConjugate

set_option autoImplicit false

/-- The compression of the plus effect has zero determinant. -/
theorem determinant (a b : ℂ) :
    ‖a‖ ^ 2 * ‖b‖ ^ 2 - ‖conj a * b‖ ^ 2 = 0 := by
  rw [Complex.norm_mul, Complex.norm_conj, mul_pow, sub_self]

/-- Scalar compression on the pair requires a silent plus detector. -/
theorem scalar {a b : ℂ} {c : ℝ}
    (left : ‖a‖ ^ 2 = c) (right : ‖b‖ ^ 2 = c) (cross : conj a * b = 0) :
    c = 0 := by
  have h := determinant a b
  rw [left, right, cross, norm_zero] at h
  nlinarith

/-- Squared Frobenius error from any scalar matrix, with the exact
minimum at half the trace. -/
theorem scalarError (a b : ℂ) (c : ℝ) :
    (‖a‖ ^ 2 - c)^2 + (‖b‖ ^ 2 - c)^2 + 2 * ‖conj a * b‖ ^ 2 =
      (‖a‖ ^ 2 + ‖b‖ ^ 2)^2 / 2 + 2 * (c - (‖a‖ ^ 2 + ‖b‖ ^ 2)/2)^2 := by
  rw [Complex.norm_mul, Complex.norm_conj]
  ring

/-- Both letters of an orthonormal pair after changing basis. -/
theorem pairSum (a b x y : ℂ) :
    ‖a*x + b*y‖^2 + ‖b*conj x - a*conj y‖^2 =
      (‖a‖^2 + ‖b‖^2) * (‖x‖^2 + ‖y‖^2) := by
  simp only [Complex.sq_norm, Complex.normSq_apply, Complex.add_re, Complex.add_im,
    Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im,
    Complex.sub_re, Complex.sub_im]
  ring

/-- The orthogonal pair (x,y), (-conj y,conj x) attains the whole
trace on one letter and zero on the other. By pairSum and nonnegativity
no orthogonal pair can have a larger difference in plus probabilities. -/
theorem distinguish (a b : ℂ) (live : 0 < ‖a‖^2 + ‖b‖^2) :
    ∃ x y : ℂ, ‖x‖^2 + ‖y‖^2 = 1 ∧
      ‖a*x + b*y‖^2 = ‖a‖^2 + ‖b‖^2 ∧ ‖b*conj x - a*conj y‖^2 = 0 := by
  let t := Real.sqrt (‖a‖^2 + ‖b‖^2)
  let x := conj a / (t : ℂ)
  let y := conj b / (t : ℂ)
  have unit : ‖x‖^2 + ‖y‖^2 = 1 := by
    simp only [x, y, Complex.norm_div, Complex.norm_conj, Complex.norm_real,
      Real.norm_of_nonneg (show 0 ≤ t from Real.sqrt_nonneg _), div_pow]
    rw [← add_div, show t^2 = ‖a‖^2 + ‖b‖^2 from Real.sq_sqrt live.le,
      div_self live.ne']
  have dark : b*conj x - a*conj y = 0 := by
    simp only [x, y, map_div₀, starRingEnd_self_apply]
    ring
  have h := pairSum a b x y
  rw [unit, mul_one, dark, norm_zero, zero_pow (by decide : (2 : ℕ) ≠ 0), add_zero] at h
  exact ⟨x,y,unit,h,by rw [dark]; simp⟩

/-- Suppose the decoder sends the fixed plus ray to the nonzero ray
(r,s). For every possible input giving that sign, the output would
have to be collinear with the input. Unnormalized coordinates suffice
since both the nonzero condition and collinearity are homogeneous. -/
theorem recovery {a b r s : ℂ} (ray : r ≠ 0 ∨ s ≠ 0)
    (decode : ∀ x y : ℂ, a*x + b*y ≠ 0 → x*s = y*r) :
    a = 0 ∧ b = 0 := by
  have left : a ≠ 0 → s = 0 := by
    intro h
    simpa using decode 1 0 (by simpa using h)
  have right : b ≠ 0 → r = 0 := by
    intro h
    simpa using (decode 0 1 (by simpa using h)).symm
  have both : a+b ≠ 0 → s = r := by
    intro h
    simpa using decode 1 1 (by simpa using h)
  rcases ray with hr|hs
  · have hb : b = 0 := by_contra fun h => hr (right h)
    refine ⟨?_,hb⟩
    by_contra ha
    exact hr ((both (by simpa [hb] using ha)).symm.trans (left ha))
  · have ha : a = 0 := by_contra fun h => hs (left h)
    refine ⟨ha,?_⟩
    by_contra hb
    exact hs ((both (by simpa [ha] using hb)).trans (right hb))

/-- For a fixed code, a lower frame bound L for both letters forces
one setting to distinguish an orthogonal pair by at least 2L/card. -/
theorem frame {ι : Type*} (S : Finset ι) (a b : ι → ℂ) {L : ℝ}
    (nonempty : S.Nonempty) (positive : 0 < L)
    (left : L ≤ ∑ i ∈ S, ‖a i‖^2) (right : L ≤ ∑ i ∈ S, ‖b i‖^2) :
    ∃ i ∈ S, ∃ x y : ℂ, ‖x‖^2 + ‖y‖^2 = 1 ∧
      2 * L / S.card ≤ ‖a i*x + b i*y‖^2 ∧ ‖b i*conj x - a i*conj y‖^2 = 0 := by
  have card : 0 < (S.card : ℝ) := Nat.cast_pos.mpr (card_pos.mpr nonempty)
  have hit : ∃ i ∈ S, 2 * L / S.card ≤ ‖a i‖^2 + ‖b i‖^2 := by
    by_contra! small
    have h := sum_lt_sum_of_nonempty nonempty small
    rw [sum_add_distrib, sum_const, nsmul_eq_mul, mul_div_cancel₀ _ card.ne'] at h
    linarith
  obtain ⟨i,hi,lower⟩ := hit
  have live := lt_of_lt_of_le (div_pos (by linarith : 0 < 2*L) card) lower
  obtain ⟨x,y,u,p,q⟩ := distinguish (a i) (b i) live
  exact ⟨i,hi,x,y,u,lower.trans_eq p.symm,q⟩

assert_no_sorry determinant
assert_no_sorry scalar
assert_no_sorry scalarError
assert_no_sorry pairSum
assert_no_sorry distinguish
assert_no_sorry recovery
assert_no_sorry frame

#print axioms determinant
#print axioms scalar
#print axioms scalarError
#print axioms pairSum
#print axioms distinguish
#print axioms recovery
#print axioms frame

end Shuttle.HandTest.RankOne
