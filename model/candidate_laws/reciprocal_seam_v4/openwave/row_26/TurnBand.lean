import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A weighted release comparison on a spherical band. The conformal
response and the identification of the optical integrand are physical
inputs. The interval check uses the mean value theorem on subintervals.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TurnBand.lean -/

namespace ReciprocalSeam.TurnBand
open Real Set Finset

noncomputable def s (r : ℝ) := √(1-2*r^2)
noncomputable def weight (r : ℝ) := 1/(r^2*s r^3)

variable {r : ℝ}

theorem slope (h : 0 < 1-2*r^2) : HasDerivAt s (-2*r/s r) r := by
  have hq : HasDerivAt (fun x : ℝ => 1-2*x^2) (-4*r) r := by
    convert (((hasDerivAt_id' r).fun_pow 2).const_mul 2).const_sub 1 using 1
    norm_num
    ring
  convert hq.sqrt h.ne' using 1
  unfold s
  ring

/-- The weighted conformal change is a pure endpoint derivative. -/
theorem conformal {ψ : ℝ → ℝ} {d D : ℝ}
    (hr : 0 < r) (h : 0 < 1-2*r^2) (hp : HasDerivAt ψ d r)
    (change : D = r^2*(1-2*r^2)*d + 2*r^3*ψ r) :
    HasDerivAt (fun x => ψ x / s x) (weight r * D) r := by
  have hs : 0 < s r := Real.sqrt_pos.mpr h
  have law : D = r^2*(s r)^2*d + 2*r^3*ψ r := by
    rw [show (s r)^2 = 1-2*r^2 from Real.sq_sqrt h.le]
    exact change
  convert hp.fun_div (slope h) hs.ne' using 1
  rw [weight, law]
  field_simp
  ring

/-- Subtract the optical reading j from the weighted response. The
remaining derivative measures a lapse term only at the two endpoints. -/
theorem optical {n : ℝ → ℝ} {d m D j : ℝ}
    (hr : 0 < r) (h : 0 < 1-2*r^2) (hn : HasDerivAt n d r)
    (release : D = r^2*((1-r^2)*d + 2*m/(1-r^2)))
    (reading : j = 2*m/((1-r^2)*s r^3) - 2*r*(2-r^2)*n r/s r^5) :
    HasDerivAt (fun x => (1-x^2)*n x/s x^3) (weight r*D-j) r := by
  have hs : 0 < s r := Real.sqrt_pos.mpr h
  have hq : HasDerivAt (fun x : ℝ => 1-x^2) (-2*r) r := by
    convert ((hasDerivAt_id' r).fun_pow 2).const_sub 1 using 1
    norm_num
  have hc : HasDerivAt (fun x => s x^3) (-6*r*s r) r := by
    convert (slope h).fun_pow 3 using 1
    norm_num
    field_simp
    ring
  have id : 2-r^2 = 3*(1-r^2)-(s r)^2 := by
    rw [show (s r)^2 = 1-2*r^2 from Real.sq_sqrt h.le]
    ring
  convert (hq.mul hn).fun_div hc (pow_ne_zero 3 hs.ne') using 1
  have hqpos : 0 < 1-r^2 := by linarith
  simp only [Pi.mul_apply, weight, release, reading, id]
  field_simp
  ring

/-- An interval accumulation with derivative g has the same increments
as any other such primitive. In particular equal anchors cancel. -/
theorem endpoint {a b : ℝ} {F I g : ℝ → ℝ} (order : a < b)
    (rate : ∀ x ∈ Icc a b, HasDerivAt F (g x) x)
    (accum : ∀ x ∈ Icc a b, HasDerivAt I (g x) x) :
    I b - I a = F b - F a := by
  have zero : ∀ x ∈ Icc a b, HasDerivAt (I-F) 0 x := by
    intro x hx
    simpa only [sub_self] using (accum x hx).sub (rate x hx)
  obtain ⟨x, _, e⟩ := exists_hasDerivAt_eq_slope (I-F) (fun _ => 0) order
    (HasDerivAt.continuousOn zero) (fun y hy => zero y (mem_Icc_of_Ioo hy))
  have eq := (eq_div_iff (sub_pos.mpr order).ne').mp e
  rw [zero_mul, Pi.sub_apply, Pi.sub_apply] at eq
  linarith

/-- A finite survey can substitute a value y per bin. Its error bound
must cover the variation of the integrand throughout the bin. -/
theorem finite_band {k : ℕ} {R y ε : ℕ → ℝ} {F g : ℝ → ℝ}
    (order : ∀ i < k, R i < R (i+1))
    (rate : ∀ i < k, ∀ x ∈ Icc (R i) (R (i+1)), HasDerivAt F (g x) x)
    (cover : ∀ i < k, ∀ x ∈ Ioo (R i) (R (i+1)), |y i - g x| ≤ ε i) :
    |(∑ i ∈ range k, (R (i+1)-R i)*y i) - (F (R k)-F (R 0))| ≤
       ∑ i ∈ range k, (R (i+1)-R i)*ε i := by
  rw [← sum_range_sub (fun i => F (R i)) k, ← sum_sub_distrib]
  apply (abs_sum_le_sum_abs _ _).trans
  refine sum_le_sum fun i hi => ?_
  have lt := mem_range.mp hi
  obtain ⟨x, hx, e⟩ := exists_hasDerivAt_eq_slope F g (order i lt)
    (HasDerivAt.continuousOn (rate i lt)) (fun z hz => rate i lt z (mem_Icc_of_Ioo hz))
  have p := sub_pos.mpr (order i lt)
  have de := (eq_div_iff p.ne').mp e
  rw [← de, mul_comm (g x), ← mul_sub, abs_mul, abs_of_pos p]
  exact mul_le_mul_of_nonneg_left (cover i lt x hx) p.le

noncomputable def pRoot (x : ℝ) := √(2-3*x^2)

/-- Use the pressure residual D−m rather than the release D alone. -/
theorem pressure_rate {ψ : ℝ → ℝ} {d P : ℝ}
    (hr : 0 < r) (h : 0 < 2-3*r^2) (hp : HasDerivAt ψ d r)
    (change : P = r^2*(2-3*r^2)*d + 3*r^3*ψ r) :
    HasDerivAt (fun x => ψ x / pRoot x) (P / (r^2*pRoot r^3)) r := by
  have hs : 0 < pRoot r := Real.sqrt_pos.mpr h
  have hq : HasDerivAt (fun x : ℝ => 2-3*x^2) (-6*r) r := by
    convert (((hasDerivAt_id' r).fun_pow 2).const_mul 3).const_sub 2 using 1
    norm_num
    ring
  have hpRoot : HasDerivAt pRoot (-3*r/pRoot r) r := by
    convert hq.sqrt h.ne' using 1
    unfold pRoot
    ring
  have law : P = r^2*(pRoot r)^2*d + 3*r^3*ψ r := by
    rw [show (pRoot r)^2 = 2-3*r^2 from Real.sq_sqrt h.le]
    exact change
  convert hp.fun_div hpRoot hs.ne' using 1
  rw [law]
  field_simp
  ring

/-- One sign on the pressure difference and two anchors remove the entire
conformal freedom. Both response residuals vanish, even at the endpoints. -/
theorem pressure_squeeze {a b : ℝ} {ψ d D m : ℝ → ℝ} (order : a < b)
    (domain : ∀ x ∈ Icc a b, 0 < x ∧ 0 < 2-3*x^2)
    (rate : ∀ x ∈ Icc a b, HasDerivAt ψ (d x) x)
    (release : ∀ x ∈ Icc a b, D x = x^2*(1-2*x^2)*d x + 2*x^3*ψ x)
    (pressure : ∀ x ∈ Icc a b, D x-m x = x^2*(2-3*x^2)*d x + 3*x^3*ψ x)
    (left : ψ a = 0) (right : ψ b = 0)
    (sign : (∀ x ∈ Icc a b, 0 ≤ D x-m x) ∨ (∀ x ∈ Icc a b, D x-m x ≤ 0)) :
    ∀ x ∈ Icc a b, ψ x = 0 ∧ D x = 0 ∧ m x = 0 := by
  let F := fun x => ψ x / pRoot x
  let g := fun x => (D x-m x) / (x^2*pRoot x^3)
  have hz : ∀ x ∈ Icc a b, 0 < pRoot x := fun x hx => Real.sqrt_pos.mpr (domain x hx).2
  have pos : ∀ x ∈ Icc a b, 0 < x^2*pRoot x^3 := fun x hx =>
    mul_pos (pow_pos (domain x hx).1 _) (pow_pos (hz x hx) _)
  have h : ∀ x ∈ Icc a b, HasDerivAt F (g x) x := fun x hx =>
    pressure_rate (domain x hx).1 (domain x hx).2 (rate x hx) (pressure x hx)
  have hc := HasDerivAt.continuousOn h
  have hd : ∀ x ∈ interior (Icc a b), HasDerivWithinAt F (g x) (interior (Icc a b)) x :=
    fun x hx => (h x (interior_subset hx)).hasDerivWithinAt
  have same : F a = F b := by simp [F, left, right]
  have hold : ∀ x ∈ Icc a b, ψ x = 0 := by
    intro x hx
    have eq : F x = F a := by
      have ha := Set.left_mem_Icc.mpr order.le
      have hb := Set.right_mem_Icc.mpr order.le
      rcases sign with up | down
      · have hm := monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc a b) hc hd
          (fun y hy => div_nonneg (up y (interior_subset hy)) (pos y (interior_subset hy)).le)
        exact le_antisymm ((hm hx hb hx.2).trans_eq same.symm) (hm ha hx hx.1)
      · have hm := antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc a b) hc hd
          (fun y hy => div_nonpos_of_nonpos_of_nonneg (down y (interior_subset hy))
            (pos y (interior_subset hy)).le)
        exact le_antisymm (hm ha hx hx.1) (same.le.trans (hm hx hb hx.2))
    change ψ x / pRoot x = ψ a / pRoot a at eq
    rw [left, zero_div, div_eq_iff (hz x hx).ne', zero_mul] at eq
    exact eq
  intro x hx
  have dz : HasDerivWithinAt ψ 0 (Icc a b) x :=
    (hasDerivWithinAt_const x (Icc a b) (0:ℝ)).congr_of_mem hold hx
  have z := UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc order x hx)
    (rate x hx).hasDerivWithinAt dz
  have hD : D x = 0 := by simp [release x hx, z, hold x hx]
  exact ⟨hold x hx, hD, by simpa [hD, z, hold x hx] using pressure x hx⟩

assert_no_sorry pressure_rate
assert_no_sorry pressure_squeeze
assert_no_sorry slope
assert_no_sorry conformal
assert_no_sorry optical
assert_no_sorry endpoint
assert_no_sorry finite_band

end ReciprocalSeam.TurnBand
