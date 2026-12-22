import Mathlib

namespace OPH.MamenasVisser.ParticleHole

/-- The actual clock effect decoder equals the source marker for every
    density input, once gain is nonzero. -/
theorem clock_marker (m gain idle : ℝ) (hg : gain ≠ 0) :
    (1/2:ℝ)+3*((idle+gain*((1/2:ℝ)-(1-m)/6))-
      (idle+gain*((1/2:ℝ)-m/6)))/gain = m := by
  field_simp [hg]
  ring

theorem restored_source_excess (host : ℝ) : host-host=0 := by ring

theorem opposite_defects (a b : ℝ) : (b-a)+(a-b)=0 := by ring

/-- A plus exchange projection commutes with any identical endpoint
    additive meter. This algebraic identity supplies the accepted-channel
    ledger without assuming anything about the refused minus turn. -/
theorem swap_projection_commutes {R : Type*} [Ring R]
    (energy swap : R) (h : energy*swap=swap*energy) :
    energy*(1+swap)=(1+swap)*energy := by
  rw [mul_add, add_mul, mul_one, one_mul, h]

/-- Any additional commuting accepted detector preserves a measured
    energy eigenspace. Its probability need not be one. -/
theorem accepted_eigenspace {V : Type*} [AddCommGroup V] [Module ℝ V]
    (E P : V →ₗ[ℝ] V) (v : V) (level : ℝ)
    (commute : ∀ x, E (P x)=P (E x)) (eigen : E v=level • v) :
    E (P v)=level • P v := by
  rw [commute, eigen, map_smul]

theorem sector_offsets_cancel (c0 c1 e0 e1 : ℝ) :
    (c1+e1+c0+e0)-(c0+c1)=e0+e1 := by ring

theorem original_high_pair_probability :
    ((2:ℚ)/36)*(1/36)*(1/2)*(1/4)*(1/4)=1/20736 := by norm_num

theorem all_positive_departure_probability :
    ((2:ℚ)/36)*((4/36)*(1/2)*(1/4)*(1/4)+(4/36)*(1/2)*(1/4))=5/5184 := by norm_num

end OPH.MamenasVisser.ParticleHole
