import Mathlib.Analysis.SpecialFunctions.Arcosh
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-!
A clock comparison in the expanding flat chart, in units of its radius.
The centre's chosen event has conformal time -1. Along the listener let
U = m + r, V = m - r, where m is remaining conformal time. The chart,
identification of causal pairs and clock calibration are hypotheses.
-/
namespace Loom.MovingHand
open Set

theorem speed_bound {u v a b p : ℝ} (hu : 0 < u) (hv : 0 ≤ v)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hp : 0 ≤ p)
    (metric : (p * (u + v))^2 ≤ 4*a*b) :
    p ≤ a/u^2 + b := by
  have hs : (p*u)^2 ≤ 4*a*b := by
    have h : p*u ≤ p*(u+v) := by linarith [mul_nonneg hp hv]
    exact le_trans (pow_le_pow_left₀ (mul_nonneg hp hu.le) h 2) metric
  have ht : (p*u^2)^2 ≤ (a + b*u^2)^2 := by
    nlinarith [mul_le_mul_of_nonneg_right hs (sq_nonneg u), sq_nonneg (a-b*u^2)]
  have hle : p*u^2 ≤ a + b*u^2 := by
    by_contra! h
    nlinarith [show 0 ≤ a + b*u^2 by positivity]
  rw [← sub_le_iff_le_add, le_div_iff₀ (sq_pos_of_pos hu)]
  linarith

-- The derivative of 1/U - V dominates the clock speed even with angular motion.
theorem duration {l r : ℝ} (hlr : l ≤ r) (U V T a b p : ℝ → ℝ)
    (cu : ContinuousOn U (Icc l r)) (cv : ContinuousOn V (Icc l r))
    (ct : ContinuousOn T (Icc l r))
    (pos : ∀ x ∈ Icc l r, 0 < U x ∧ 0 ≤ V x)
    (du : ∀ x ∈ Ioo l r, HasDerivAt U (-a x) x)
    (dv : ∀ x ∈ Ioo l r, HasDerivAt V (-b x) x)
    (dt : ∀ x ∈ Ioo l r, HasDerivAt T (p x) x)
    (future : ∀ x ∈ Ioo l r, 0 ≤ a x ∧ 0 ≤ b x ∧ 0 ≤ p x)
    (metric : ∀ x ∈ Ioo l r, (p x * (U x + V x))^2 ≤ 4*a x*b x)
    (early : V l < 1) (late : 1 < U r) :
    T r - T l < 2 := by
  let f := fun x => (U x)⁻¹ - V x - T x
  have h : ∀ x ∈ interior (Icc l r), ∃ y, HasDerivAt f y x ∧ 0 ≤ y := by
    rw [interior_Icc]
    intro x hx
    obtain ⟨hu,hv⟩ := pos x (Ioo_subset_Icc_self hx)
    obtain ⟨ha,hb,hp⟩ := future x hx
    refine ⟨_, (((du x hx).inv hu.ne').sub (dv x hx)).sub (dt x hx), ?_⟩
    rw [neg_neg, sub_neg_eq_add]
    exact sub_nonneg.mpr (speed_bound hu hv ha hb hp (metric x hx))
  have hm : MonotoneOn f (Icc l r) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc l r)
    · exact ((cu.inv₀ (fun x hx => (pos x hx).1.ne')).sub cv).sub ct
    · intro x hx
      exact (h x hx).choose_spec.1.differentiableAt.differentiableWithinAt
    · intro x hx
      rw [(h x hx).choose_spec.1.deriv]
      exact (h x hx).choose_spec.2
  have he := hm (left_mem_Icc.mpr hlr) (right_mem_Icc.mpr hlr) hlr
  dsimp [f] at he
  have low := inv_pos.mpr (pos l (left_mem_Icc.mpr hlr)).1
  have high := (pos r (right_mem_Icc.mpr hlr)).2
  have top : (U r)⁻¹ < 1 := by simpa using one_div_lt_one_div_of_lt zero_lt_one late
  linarith

-- The duration function from the past corner gives a tighter bound.
noncomputable def z (u v : ℝ) := (u + 2 - v) / (u + v)

theorem inside {u v : ℝ} (hu : 1 < u) (hv : 0 ≤ v) (ht : v < 1) :
    1 < z u v ∧ z u v < 3 := by
  unfold z
  rw [lt_div_iff₀ (by linarith : 0 < u + v), div_lt_iff₀ (by linarith : 0 < u + v)]
  constructor <;> linarith

theorem arcosh_speed {u v a b p : ℝ} (hu : 1 < u) (hv : 0 ≤ v) (ht : v < 1)
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (metric : (p * (u + v))^2 ≤ 4*a*b) :
    p ≤ (Real.sqrt (z u v ^ 2 - 1))⁻¹ *
      (((-a - -b) * (u + v) - (u + 2 - v) * (-a + -b)) / (u + v)^2) := by
  have h₁ := (inside hu hv ht).1
  have hd : 0 < u+v := by linarith
  have hq : 0 < z u v ^ 2 - 1 := by nlinarith
  have hsq : (Real.sqrt (z u v ^ 2 - 1) * (u+v))^2 = 4*(1-v)*(u+1) := by
    rw [mul_pow, Real.sq_sqrt hq.le]
    unfold z
    field_simp
    ring
  rw [inv_mul_eq_div, le_div_iff₀ (Real.sqrt_pos.mpr hq), le_div_iff₀ (sq_pos_of_pos hd)]
  have ht₁ : (p * Real.sqrt (z u v ^ 2 - 1) * (u+v)^2)^2 ≤
                 (2 * (a*(1-v)+b*(u+1)))^2 := by
    rw [show p * Real.sqrt (z u v ^ 2 - 1) * (u+v)^2 =
          p * (u+v) * (Real.sqrt (z u v ^ 2 - 1) * (u+v)) by ring, mul_pow, hsq]
    have hpos : 0 ≤ 4*(1-v)*(u+1) := by
      have : 0 < 1-v := by linarith
      have : 0 < u+1 := by linarith
      positivity
    nlinarith only [mul_le_mul_of_nonneg_right metric hpos, sq_nonneg (a*(1-v)-b*(u+1))]
  rw [show (-a - -b) * (u + v) - (u + 2 - v) * (-a + -b) =
      2 * (a*(1-v)+b*(u+1)) by ring]
  have hpos : 0 ≤ 2*(a*(1-v)+b*(u+1)) :=
    mul_nonneg (by norm_num) (add_nonneg (mul_nonneg ha (by linarith)) (mul_nonneg hb (by linarith)))
  nlinarith

theorem tighter_duration {l r : ℝ} (hlr : l ≤ r) (U V T a b p : ℝ → ℝ)
    (cu : ContinuousOn U (Icc l r)) (cv : ContinuousOn V (Icc l r))
    (ct : ContinuousOn T (Icc l r))
    (pos : ∀ x ∈ Icc l r, 1 < U x ∧ 0 ≤ V x ∧ V x < 1)
    (du : ∀ x ∈ Ioo l r, HasDerivAt U (-a x) x)
    (dv : ∀ x ∈ Ioo l r, HasDerivAt V (-b x) x)
    (dt : ∀ x ∈ Ioo l r, HasDerivAt T (p x) x)
    (future : ∀ x ∈ Ioo l r, 0 ≤ a x ∧ 0 ≤ b x)
    (metric : ∀ x ∈ Ioo l r, (p x * (U x + V x))^2 ≤ 4*a x*b x) :
    T r - T l < Real.arcosh 3 := by
  let f := fun x => Real.arcosh (z (U x) (V x)) - T x
  have hz : ∀ x ∈ Icc l r, 1 < z (U x) (V x) ∧ z (U x) (V x) < 3 := by
    intro x hx
    obtain ⟨hu,hv,ht⟩ := pos x hx
    exact inside hu hv ht
  have den : ∀ x ∈ Icc l r, U x + V x ≠ 0 := by
    intro x hx
    obtain ⟨hu,hv,_⟩ := pos x hx
    linarith
  have h : ∀ x ∈ interior (Icc l r), ∃ y, HasDerivAt f y x ∧ 0 ≤ y := by
    rw [interior_Icc]
    intro x hx
    have hi := Ioo_subset_Icc_self hx
    obtain ⟨hu,hv,ht⟩ := pos x hi
    obtain ⟨ha,hb⟩ := future x hx
    have dz := (((du x hx).add_const 2).sub (dv x hx)).div ((du x hx).add (dv x hx)) (den x hi)
    have ha' := Real.hasDerivAt_arcosh (x := z (U x) (V x)) (hz x hi).1
    have hc := ha'.comp x dz
    exact ⟨_, hc.sub (dt x hx),
        sub_nonneg.mpr (arcosh_speed hu hv ht ha hb (metric x hx))⟩
  have hm : MonotoneOn f (Icc l r) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc l r)
    · have cz : ContinuousOn (fun x => z (U x) (V x)) (Icc l r) :=
        ((cu.add continuousOn_const).sub cv).div (cu.add cv) den
      exact (Real.continuousOn_arcosh.comp cz (fun x hx => (hz x hx).1.le)).sub ct
    · intro x hx
      exact (h x hx).choose_spec.1.differentiableAt.differentiableWithinAt
    · intro x hx
      rw [(h x hx).choose_spec.1.deriv]
      exact (h x hx).choose_spec.2
  have he := hm (left_mem_Icc.mpr hlr) (right_mem_Icc.mpr hlr) hlr
  dsimp [f] at he
  have low := Real.arcosh_pos (hz l (left_mem_Icc.mpr hlr)).1
  obtain ⟨hr,hs⟩ := hz r (right_mem_Icc.mpr hlr)
  have top := (Real.arcosh_lt_arcosh (by linarith : 0 < z (U r) (V r)) (by norm_num : (0:ℝ)<3)).mpr hs
  linarith

assert_no_sorry tighter_duration

-- A detector which has already sampled a local change cannot simply be
-- a copy made before it. This part requires the distinct response premise.
theorem two_signals {a b d m : ℝ} (first : 1-a ≤ d) (second : d ≤ b-m)
    (received : 0 < m) : 1 < a+b := by linarith

-- The earlier non-relations and the later relations bracket one distance.
theorem two_windows {i j k l d x y : ℝ} (h₁ : i-x < d) (h₂ : x-j < d)
    (h₃ : d ≤ k-y) (h₄ : d ≤ y-l) : i-j < k-l := by linarith

assert_no_sorry speed_bound
assert_no_sorry duration
assert_no_sorry two_signals
assert_no_sorry two_windows
end Loom.MovingHand
