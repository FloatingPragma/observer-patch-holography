import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The regional implication on a common space of admitted variations.
Full entropy rank, the code-to-area rule and the two leading regional
identities are hypotheses. No proper volume reader is selected here. -/

namespace ReciprocalSeam.CodeStationarity

variable {T : Type*} [AddCommGroup T] [Module ℝ T]

/-- Stationarity at fixed volume forces proportionality if the total
entropy has a nonzero variation. -/
theorem proportional (S V : T →ₗ[ℝ] ℝ) (stationary : ∀ x, V x = 0 → S x = 0)
    (y : T) (hy : S y ≠ 0) :
    ∃ a : ℝ, a ≠ 0 ∧ ∀ x, S x = a * V x := by
  have hv : V y ≠ 0 := fun h => hy (stationary y h)
  refine ⟨S y / V y, div_ne_zero hy hv, fun x => ?_⟩
  have hz := stationary (V y • x - V x • y) (by
    simp only [map_sub, map_smul, smul_eq_mul]
    ring)
  simp only [map_sub, map_smul, smul_eq_mul] at hz
  rw [div_mul_eq_mul_div, eq_div_iff hv, mul_comm (S x), mul_comm (S y)]
  exact sub_eq_zero.mp hz

/-- An area contribution c times the derivative of log 3 + Hrest − H. -/
noncomputable def total (H Hrest : T →ₗ[ℝ] ℝ) (c : ℝ) : T →ₗ[ℝ] ℝ :=
  (1-c) • H + c • Hrest

/-- G4 on both separate volume kernels contradicts the common G2
comparison on their intersection, for every relative normalization k. -/
theorem conflict (H5 H4 H3 H2 V5 V3 : T →ₗ[ℝ] ℝ)
    (c5 c3 k : ℝ) (hc5 : c5 ≠ 0) (hc3 : c3 ≠ 0)
    (full : ∀ a b c d : ℝ, ∃ x, H5 x = a ∧ H4 x = b ∧ H3 x = c ∧ H2 x = d)
    (outer : ∀ x, V5 x = 0 → total H5 H4 c5 x = 0)
    (inner : ∀ x, V3 x = 0 → total H3 H2 c3 x = 0)
    (common : ∀ x, V5 x = 0 → V3 x = 0 → H5 x = k * H3 x) : False := by
  obtain ⟨y, a, b, c, d⟩ := full 0 1 0 1
  obtain ⟨u, hu, su⟩ := proportional _ _ outer y (by simp [total, a, b, hc5])
  obtain ⟨v, hv, sv⟩ := proportional _ _ inner y (by simp [total, c, d, hc3])
  obtain ⟨x, e, f, g, h⟩ := full 1 (1 - 1 / c5) 0 0
  have zero5 : total H5 H4 c5 x = 0 := by
    simp only [total, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, e, f]
    field_simp
    ring
  have zero3 : total H3 H2 c3 x = 0 := by simp [total, g, h]
  rw [su] at zero5
  rw [sv] at zero3
  have bad := common x ((mul_eq_zero.mp zero5).resolve_left hu)
    ((mul_eq_zero.mp zero3).resolve_left hv)
  simp [e, g] at bad

assert_no_sorry proportional
assert_no_sorry conflict
#print axioms conflict

end ReciprocalSeam.CodeStationarity
