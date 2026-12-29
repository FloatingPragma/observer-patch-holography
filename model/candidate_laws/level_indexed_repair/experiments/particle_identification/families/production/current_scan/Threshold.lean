import Mathlib.Analysis.Normed.Module.Basic

/-! For fixed threshold m >= 0 and future-directed four-momentum (E,p),
W >= m iff E >= ‖(p,m)‖ in the Euclidean spatial space augmented by one
coordinate. A common target contribution may be included in both endpoints.
If both endpoints are above the threshold then so is their affine mixture,
with no assumptions on the incident masses, energies, or angle. -/

namespace OPH.IncomingThreshold

theorem convex_threshold {V : Type*} [SeminormedAddCommGroup V] [NormedSpace ℝ V]
    {x y : V} {e f t : ℝ} (hx : ‖x‖ ≤ e) (hy : ‖y‖ ≤ f)
    (ht : 0 ≤ t) (ht' : t ≤ 1) :
    ‖t • x + (1 - t) • y‖ ≤ t * e + (1 - t) * f := by
  have h₁ : 0 ≤ 1 - t := sub_nonneg.mpr ht'
  calc
    _ ≤ ‖t • x‖ + ‖(1 - t) • y‖ := norm_add_le _ _
    _ = t * ‖x‖ + (1 - t) * ‖y‖ := by
      rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs,
          abs_of_nonneg ht, abs_of_nonneg h₁]
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_left hx ht)
                        (mul_le_mul_of_nonneg_left hy h₁)

end OPH.IncomingThreshold
