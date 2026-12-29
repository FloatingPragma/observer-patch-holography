import Mathlib.InformationTheory.KullbackLeibler.KLFun
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.CountedSector
open Real InformationTheory

/-- s is the singleton's full probability, d the full doubleton mass.
All unaltered classes, including zero-weight classes, contribute the constant B. -/
noncomputable def entropyPath (B s d t : ℝ) : ℝ :=
  B + negMulLog (s-t) + negMulLog (d+t)

theorem transfer_slope (B s d : ℝ) (hs : 0 < s) (hd : 0 < d) :
    HasDerivAt (entropyPath B s d) (log (s/d)) 0 := by
  have f := (hasDerivAt_const (0:ℝ) s).sub (hasDerivAt_id (0:ℝ))
  have g := (hasDerivAt_const (0:ℝ) d).add (hasDerivAt_id (0:ℝ))
  have f' : HasDerivAt (fun t : ℝ => negMulLog (s-t)) ((-log s-1)*(0-1)) 0 := by
    simpa using (hasDerivAt_negMulLog (x:=s-0) (by simpa using hs.ne')).comp 0 f
  have g' : HasDerivAt (fun t : ℝ => negMulLog (d+t)) ((-log d-1)*(0+1)) 0 := by
    simpa using (hasDerivAt_negMulLog (x:=d+0) (by simpa using hd.ne')).comp 0 g
  unfold entropyPath
  convert ((hasDerivAt_const (0:ℝ) B).add f').add g' using 1
  simp [Real.log_div hs.ne' hd.ne']
  ring

/-- Transfer to either equally weighted member. At a finer cut, both
participating arms have the same singleton weight. -/
theorem equal_arm_slopes (B u : ℝ) (hu : 0 < u) :
    HasDerivAt (entropyPath B u (2*u)) (-log 2) 0 ∧
    HasDerivAt (entropyPath B u u) 0 0 := by
  constructor
  · have h := transfer_slope B u (2*u) hu (by positivity)
    rwa [show u/(2*u) = (2:ℝ)⁻¹ by field_simp, Real.log_inv] at h
  · simpa [hu.ne'] using transfer_slope B u u hu hu

/-- Only the doubleton contributes changing log count. -/
theorem openness_slope (B d : ℝ) :
    HasDerivAt (fun t : ℝ => B+(d+t)*log 2) (log 2) 0 := by
  simpa only [Pi.add_apply, id_eq, zero_add, one_mul] using (hasDerivAt_const (0:ℝ) B).add
    (((hasDerivAt_const (0:ℝ) d).add (hasDerivAt_id (0:ℝ))).mul_const (log 2))

/-- A swap confined to the two members of the doubleton preserves the
coarse book for the entire feasible interval. -/
theorem invisible_swap (B s x y t : ℝ) :
    B+negMulLog s+negMulLog ((x-t)+(y+t)) = B+negMulLog s+negMulLog (x+y) := by
  rw [show (x-t)+(y+t) = x+y by ring]

/-- The difference of refined and coarse slopes cancels the initial
singleton mass even with unequal probabilities. -/
theorem refinement_gap (s x y : ℝ) (hs : 0 < s) (hx : 0 < x) (hy : 0 < y) :
    log (s/x)-log (s/(x+y)) = log ((x+y)/x) := by
  rw [Real.log_div hs.ne' hx.ne', Real.log_div hs.ne' (by positivity : x+y ≠ 0),
    Real.log_div (by positivity : x+y ≠ 0) hx.ne']
  ring

theorem reciprocal_gaps (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    exp (-log ((x+y)/x)) + exp (-log ((x+y)/y)) = 1 := by
  rw [Real.exp_neg, Real.exp_neg, Real.exp_log (by positivity), Real.exp_log (by positivity)]
  field_simp

/-- An independent multiplicative error allowance on twice the measured
singleton/doubleton odds bounds the entropy-slope error in nats. -/
theorem odds_error (r κ : ℝ) (hr : 0 < r) (hk : 0 < κ)
    (lo : κ⁻¹ ≤ 2*r) (hi : 2*r ≤ κ) : |log r - (-log 2)| ≤ log κ := by
  have lower := Real.log_le_log (inv_pos.mpr hk) lo
  have upper := Real.log_le_log (by positivity : 0 < 2*r) hi
  rw [Real.log_inv, Real.log_mul (by norm_num) hr.ne'] at lower
  rw [Real.log_mul (by norm_num) hr.ne'] at upper
  exact abs_le.mpr ⟨by linarith, by linarith⟩

noncomputable def stock (s d : ℝ) : ℝ := negMulLog s + negMulLog d + d*log 2

private theorem kl_term (x q : ℝ) (hq : 0 < q) :
    q*klFun (x/q) = -negMulLog x - x*log q + q-x := by
  by_cases hx : x=0
  · simp [hx, klFun, negMulLog]
  · rw [klFun_apply, Real.log_div hx hq.ne']
    unfold negMulLog
    field_simp

/-- Nonnegative deficit for every fixed-total reallocation in the sector.
Equality fixes the two measured class masses; it leaves their internal split free. -/
theorem restricted_maximum (u s d : ℝ) (hu : 0 < u) (hs : 0 ≤ s) (hd : 0 ≤ d)
    (total : s+d = 3*u) :
    stock s d ≤ 3*negMulLog u ∧
      (stock s d = 3*negMulLog u ↔ s=u ∧ d=2*u) := by
  have h2 : 0 < 2*u := by positivity
  have gap : 3*negMulLog u - stock s d =
      u*klFun (s/u) + (2*u)*klFun (d/(2*u)) := by
    rw [kl_term _ _ hu, kl_term _ _ h2, Real.log_mul (by norm_num) hu.ne']
    unfold stock negMulLog
    linear_combination (log u + 1) * total
  have n1 := klFun_nonneg (div_nonneg hs hu.le)
  have n2 := klFun_nonneg (div_nonneg hd h2.le)
  have t1 := mul_nonneg hu.le n1
  have t2 := mul_nonneg h2.le n2
  refine ⟨by linarith, ⟨?_, ?_⟩⟩
  · intro eq
    have z1 : klFun (s/u)=0 := (mul_eq_zero.mp (by linarith : u*klFun (s/u)=0)).resolve_left hu.ne'
    have z2 : klFun (d/(2*u))=0 := (mul_eq_zero.mp (by linarith : (2*u)*klFun (d/(2*u))=0)).resolve_left h2.ne'
    exact ⟨(div_eq_one_iff_eq hu.ne').mp ((klFun_eq_zero_iff (div_nonneg hs hu.le)).mp z1),
      (div_eq_one_iff_eq h2.ne').mp ((klFun_eq_zero_iff (div_nonneg hd h2.le)).mp z2)⟩
  · rintro ⟨rfl,rfl⟩
    simp [hu.ne', h2.ne', klFun_one] at gap
    linarith

/-- Combining the two independently surveyed bands cancels the absolute
outer entropy slope on a common-conversion branch. -/
theorem combine_shells (a b c U V g sa sb : ℝ) (hcb : b < c)
    (inner : (b^2-a^2)*U = g*(b*sb-a*sa))
    (outer : (c^2-b^2)*V = g*(c-b)*sb) :
    (b-a)*((a+b)*U-(b+c)*V) = g*a*(sb-sa) := by
  have hv : (b+c)*V = g*sb := by
    have z : (c-b)*((b+c)*V-g*sb) = 0 := by linear_combination outer
    exact sub_eq_zero.mp ((mul_eq_zero.mp z).resolve_left (sub_ne_zero.mpr hcb.ne'))
  linear_combination inner - (b-a)*hv

theorem weighted_gap_positive (g a s x y : ℝ) (hg : 0 < g) (ha : 0 < a)
    (hs : 0 < s) (hx : 0 < x) (hy : 0 < y) :
    0 < g*a*(log (s/x)-log (s/(x+y))) := by
  rw [refinement_gap s x y hs hx hy]
  exact mul_pos (mul_pos hg ha) (Real.log_pos ((one_lt_div hx).mpr (lt_add_of_pos_right x hy)))

assert_no_sorry transfer_slope
assert_no_sorry equal_arm_slopes
assert_no_sorry openness_slope
assert_no_sorry invisible_swap
assert_no_sorry refinement_gap
assert_no_sorry reciprocal_gaps
assert_no_sorry odds_error
assert_no_sorry restricted_maximum
assert_no_sorry combine_shells
assert_no_sorry weighted_gap_positive
end OPH.CountedSector
