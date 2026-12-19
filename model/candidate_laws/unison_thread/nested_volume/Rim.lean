import Geometry.SourceNetVolumeError
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import Mathlib.Util.AssertNoSorry

/-! A local necessary condition for the three-dimensional covering assumption,
and finite algebra for the independent counting tests. -/

namespace Thread.NestedVolume

open OPH.SourceNetVolumeError OPH.SourceNetCausalCone
open scoped RealInnerProductSpace
open Module Submodule

/-- Three displacement vectors always leave a closed empty hemisphere. -/
theorem separating_direction (x y z : Carrier) :
    ∃ e : Carrier, ‖e‖ = 1 ∧ ⟪x,e⟫ = 0 ∧ ⟪y,e⟫ = 0 ∧ ⟪z,e⟫ ≤ 0 := by
  classical
  let f : Finset Carrier := {x,y}
  let K := span ℝ (f : Set Carrier)
  have hK : Kᗮ ≠ ⊥ := by
    intro hh
    have h : finrank ℝ K ≤ f.card := finrank_span_finset_le_card f
    have h2 : f.card ≤ 2 := by simpa [f] using Finset.card_insert_le x ({y} : Finset Carrier)
    rw [orthogonal_eq_bot_iff.mp hh, finrank_top, finrank_euclideanSpace, Fintype.card_fin] at h
    omega
  obtain ⟨v, hv, hn⟩ := exists_mem_ne_zero_of_ne_bot hK
  let u := ‖v‖⁻¹ • v
  have hu : u ∈ Kᗮ := Kᗮ.smul_mem _ hv
  have hu1 : ‖u‖ = 1 := by
    simp [u, norm_smul, hn]
  have hx : ⟪x,u⟫ = 0 := (K.mem_orthogonal u).mp hu x (subset_span (by simp [f]))
  have hy : ⟪y,u⟫ = 0 := (K.mem_orthogonal u).mp hu y (subset_span (by simp [f]))
  rcases le_total ⟪z,u⟫ 0 with h|h
  · exact ⟨u, hu1, hx, hy, h⟩
  · exact ⟨-u, by simpa, by simp [hx], by simp [hy], by simpa using h⟩

/-- A buffered site must have a fourth peer. The only geometric inputs are
the source-net cover and the indicated interior sphere around the site. -/
theorem fourth_peer {Ω S : Set Carrier} {a h : ℝ} (s x y z : Carrier)
    (cover : Covers Ω S h) (hh : 0 ≤ h) (ha : 2 * h < a)
    (buffer : ∀ e : Carrier, ‖e‖ = 1 → s + (a/2) • e ∈ Ω) :
    ∃ p ∈ S, ‖p - s‖ < a ∧ p ≠ s ∧ p ≠ x ∧ p ≠ y ∧ p ≠ z := by
  obtain ⟨e, he, hx, hy, hz⟩ := separating_direction (x-s) (y-s) (z-s)
  obtain ⟨p, hp, hb⟩ := cover _ (buffer e he)
  rw [← sub_sub] at hb
  have half : 0 < a/2 := by linarith
  have norm : ‖(a/2) • e‖ = a/2 := by
    rw [norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_pos half]
  have short : ‖p - s‖ < a := by
    have ht := norm_add_le (p - s - (a/2) • e) ((a/2) • e)
    rw [sub_add_cancel, norm] at ht
    linarith
  have pos : 0 < ⟪p-s,e⟫ := by
    have hl := pow_lt_pow_left₀ (show ‖p - s - (a/2) • e‖ < a/2 by linarith)
      (norm_nonneg _) (show 2 ≠ 0 by decide)
    rw [norm_sub_sq_real, norm, real_inner_smul_right] at hl
    by_contra! hn
    nlinarith [sq_nonneg ‖p-s‖, mul_nonpos_of_nonneg_of_nonpos half.le hn]
  refine ⟨p,hp,short,?_,?_,?_,?_⟩
  · rintro rfl
    simp at pos
  · rintro rfl
    linarith
  · rintro rfl
    linarith
  · rintro rfl
    linarith

theorem necessary_error (x y z lo mid hi ε : ℝ)
    (hl : lo ≤ (1+ε)*x) (hm : (1-ε)*y ≤ mid) (hh : hi ≤ (1+ε)*z)
    (cv : 2*mid ≤ lo+hi) :
    2*y-x-z ≤ ε*(2*y+x+z) := by linarith

theorem calibrated_rim (A C ρ H : ℝ) (hc : 0 < C) (hr : 0 < ρ)
    (h : 2*H = ρ*C*A) : A = (2*H)/(ρ*C) := by
  rw [eq_div_iff (mul_pos hr hc).ne', h, mul_comm]

assert_no_sorry fourth_peer
assert_no_sorry necessary_error
assert_no_sorry calibrated_rim
#print axioms fourth_peer
#print axioms necessary_error
#print axioms calibrated_rim

end Thread.NestedVolume
