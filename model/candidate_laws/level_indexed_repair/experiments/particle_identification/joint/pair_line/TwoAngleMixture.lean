import Mathlib.Tactic

/-! The same finite distribution of kinematic classes is sampled at both
angles. Each class uses its own incident-energy normalization. `ClassShell`
takes the factored elastic mass-shell identity and positive denominator
proved in `TwoAngles.lean` as inputs. It does not assume a massless class. -/

namespace OPH.TwoAngleMixture

noncomputable def response (u : ℝ) := u/(2-u)
private noncomputable def slope (b : ℝ) := 2/(2-b)^2
noncomputable def massFactor (u v : ℝ) := (1-2*u+v)/(u*(2-u))
noncomputable def curvature (u b : ℝ) := 2/((2-u)*(2-b)^2)

structure ClassShell (u v z : ℝ) : Prop where
  u_pos : 0 < u
  u_lt : u < 1
  mass_nonneg : 0 ≤ z
  denominator_pos : 0 < 1-2*u+v
  factored : z*(1-2*u+v) = u*((2-u)*v-u)

noncomputable def classGap (u v z b : ℝ) := z*massFactor u v + curvature u b*(u-b)^2

theorem gap_identity {u v z b : ℝ} (h : ClassShell u v z) (hb : b < 1) :
    v-response b-slope b*(u-b) = classGap u v z b := by
  have du : 0 < 2-u := by linarith [h.u_lt]
  have db : 0 < 2-b := by linarith
  have one : v-response u = z*massFactor u v := by
    unfold response massFactor
    field_simp [du.ne', h.u_pos.ne']
    nlinarith only [h.factored]
  have two : response u-response b-slope b*(u-b) = curvature u b*(u-b)^2 := by
    unfold response slope curvature
    field_simp [du.ne', db.ne']
    ring
  unfold classGap
  linarith only [one, two]

private theorem factors_positive {u v z b : ℝ} (h : ClassShell u v z) (hb : b < 1) :
    0 < massFactor u v ∧ 0 < curvature u b := by
  have du : 0 < 2-u := by linarith [h.u_lt]
  have db : 0 < 2-b := by linarith
  exact ⟨div_pos h.denominator_pos (mul_pos h.u_pos du),
    div_pos (by norm_num) (mul_pos du (pow_pos db 2))⟩

theorem gap_nonneg {u v z b : ℝ} (h : ClassShell u v z) (hb : b < 1) :
    0 ≤ classGap u v z b := by
  obtain ⟨m, c⟩ := factors_positive h hb
  exact add_nonneg (mul_nonneg h.mass_nonneg m.le) (mul_nonneg c.le (sq_nonneg _))

theorem gap_zero_iff {u v z b : ℝ} (h : ClassShell u v z) (hb : b < 1) :
    classGap u v z b = 0 ↔ z = 0 ∧ u = b := by
  obtain ⟨m, c⟩ := factors_positive h hb
  constructor
  · intro zero
    have terms := (add_eq_zero_iff_of_nonneg (mul_nonneg h.mass_nonneg m.le)
      (mul_nonneg c.le (sq_nonneg (u-b)))).mp zero
    have sq := (mul_eq_zero.mp terms.2).resolve_left c.ne'
    exact ⟨(mul_eq_zero.mp terms.1).resolve_right m.ne', sub_eq_zero.mp (by simpa using sq)⟩
  · rintro ⟨rfl, rfl⟩
    simp [classGap]

variable {ι : Type*} (s : Finset ι) (w u v z : ι → ℝ) {b : ℝ}
variable (shell : ∀ i ∈ s, ClassShell (u i) (v i) (z i))
variable (norm : ∑ i ∈ s, w i = 1) (mean : ∑ i ∈ s, w i*u i = b)
include shell norm mean

/-- The observable excess is an exact sum of a mass term and the strict
Jensen gap for each occupied class. -/
theorem mixture_gap (hb : b < 1) :
    (∑ i ∈ s, w i*v i) - response b = ∑ i ∈ s, w i*classGap (u i) (v i) (z i) b := by
  have centered : ∑ i ∈ s, w i*(u i-b) = 0 := by
    simp_rw [mul_sub]
    rw [Finset.sum_sub_distrib, ← Finset.sum_mul, mean, norm]
    ring
  calc
    _ = ∑ i ∈ s, w i*(v i-response b-slope b*(u i-b)) := by
      have point (i : ι) : w i*(v i-response b-slope b*(u i-b)) =
          (w i*v i-w i*response b) - slope b*(w i*(u i-b)) := by ring
      simp_rw [point]
      rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum,
        norm, centered]
      ring
    _ = _ := Finset.sum_congr rfl fun i hi => congrArg (w i * ·) (gap_identity (shell i hi) hb)

theorem sharp_null_test (hw : ∀ i ∈ s, 0 ≤ w i) (hb : b < 1) :
    response b ≤ ∑ i ∈ s, w i*v i ∧
    ((∑ i ∈ s, w i*v i) = response b ↔ ∀ i ∈ s, 0 < w i → z i = 0 ∧ u i = b) := by
  have eq := mixture_gap s w u v z shell norm mean hb
  have nonneg (i) (hi : i ∈ s) : 0 ≤ w i*classGap (u i) (v i) (z i) b :=
    mul_nonneg (hw i hi) (gap_nonneg (shell i hi) hb)
  refine ⟨by linarith only [eq, Finset.sum_nonneg nonneg], ?_⟩
  constructor
  · intro bar i hi bright
    rw [bar, sub_self] at eq
    have each := (Finset.sum_eq_zero_iff_of_nonneg nonneg).mp eq.symm i hi
    exact (gap_zero_iff (shell i hi) hb).mp ((mul_eq_zero.mp each).resolve_left bright.ne')
  · intro every
    have zero := Finset.sum_eq_zero (s := s) (f := fun i => w i*classGap (u i) (v i) (z i) b)
      (fun i hi => by
        change w i*classGap (u i) (v i) (z i) b = 0
        by_cases dark : w i = 0
        · simp [dark]
        · rw [(gap_zero_iff (shell i hi) hb).mpr (every i hi (lt_of_le_of_ne (hw i hi) (Ne.symm dark))), mul_zero])
    linarith only [eq, zero]

/-- The half/third mixture fixes both mass ratios in every positive-weight
class when that class also obeys the right-angle target-shell equation. -/
theorem half_third (a : ι → ℝ) (target : ∀ i ∈ s, a i*(1-u i) = u i-z i)
    (hw : ∀ i ∈ s, 0 ≤ w i) (half : b = 1/2) (third : ∑ i ∈ s, w i*v i = 1/3) :
    ∀ i ∈ s, 0 < w i → z i = 0 ∧ u i = 1/2 ∧ a i = 1 := by
  have saturated : (∑ i ∈ s, w i*v i) = response b := by rw [half, third]; norm_num [response]
  have test := sharp_null_test s w u v z shell norm mean hw (by rw [half]; norm_num)
  intro i hi bright
  obtain ⟨mass, angle⟩ := test.2.mp saturated i hi bright
  have right := target i hi
  rw [mass, angle, half] at right
  exact ⟨mass, angle.trans half, by linarith⟩

end OPH.TwoAngleMixture
