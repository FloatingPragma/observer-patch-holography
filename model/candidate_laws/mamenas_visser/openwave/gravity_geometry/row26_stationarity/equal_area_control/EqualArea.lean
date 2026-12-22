import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

namespace MamenasVisser.EqualArea

/-- Once half the sum of cap heights h and slant lengths y are fixed,
this difference realizes both cap quadratics. -/
theorem cap_pair (h y k delta : ℝ) (hy : y ≠ 0)
    (branch : delta^2*(y^2-h^2)=y^2*(y^2-h^2-k)) :
    (y+h*delta/y)^2=(h+delta)^2+k ∧
    (y-h*delta/y)^2=(h-delta)^2+k := by
  constructor <;> field_simp [hy] <;> nlinarith only [branch]

/-- A finite isogeometric pair whose observable entropies differ
excludes every function of those two values, without any smoothness. -/
theorem no_area_volume_function (a₁ a₂ v₁ v₂ s₁ s₂ : ℝ)
    (ha : a₁=a₂) (hv : v₁=v₂) (hs : s₁≠s₂) :
    ¬ ∃ f : ℝ → ℝ → ℝ, s₁=f a₁ v₁ ∧ s₂=f a₂ v₂ := by
  rintro ⟨f,h₁,h₂⟩
  exact hs (by rw [h₁,h₂,ha,hv])

/-- Equal intrinsic readings with different word entropies disallow any
single-valued rule on those readings, including a rule on area, enclosed
volume and curvature, regardless of regularity. -/
theorem no_intrinsic_function {X Y : Type*} (geometry : X → Y) (entropy : X → ℝ)
    (x y : X) (equal : geometry x = geometry y) (gap : entropy x ≠ entropy y) :
    ¬ ∃ formula : Y → ℝ, ∀ z, entropy z = formula (geometry z) := by
  rintro ⟨formula, attached⟩
  exact gap (by rw [attached x, attached y, equal])

theorem observable_error_floor (s₁ s₂ budget error : ℝ)
    (ha : |s₁-budget|≤error) (hb : |s₂-budget|≤error) :
    |s₁-s₂|≤2*error := by
  calc
    |s₁-s₂| = |(s₁-budget)-(s₂-budget)| := by congr 1; ring
    _ ≤ |s₁-budget|+|s₂-budget| := abs_sub _ _
    _ ≤ 2*error := by linarith

/-- Parallel bodies' ordinary tension determinant is a quadratic in s.
This sign certificate excludes every nonnegative offset. -/
theorem all_outward_offsets (a b c : ℝ) (ha : a < 0) (hb : b ≤ 0) (hc : c ≤ 0)
    (s : ℝ) (hs : 0 ≤ s) : a + s*b + s^2*c < 0 := by
  have h₁ := mul_nonpos_of_nonneg_of_nonpos hs hb
  have h₂ := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg s) hc
  linarith

/-- An independently calibrated score discharges the corrected finite
entropy bound, with strict inequality for a positive relative entropy. -/
theorem work_ceiling (dS work deficit : ℝ) (balance : dS=work-deficit)
    (positive : 0<deficit) : dS-work<0 := by linarith

def signedVolume (a b c : Fin 3 → ℝ) : ℝ :=
  a 0*(b 1*c 2-b 2*c 1)+a 1*(b 2*c 0-b 0*c 2)+a 2*(b 0*c 1-b 1*c 0)

/-- The all-offset test is an exact determinant for the two parallel-body
functionals, allowing the proper volume of the offset surface to vary too. -/
theorem parallel_polynomial (p a v c : Fin 3 → ℝ) (s : ℝ) :
    signedVolume p (fun i => a i + 2*s*c i) (fun i => v i + s*a i + s^2*c i) =
    signedVolume p a v + 2*s*signedVolume p c v - s^2*signedVolume p a c := by
  unfold signedVolume
  ring

/-- Local modular potentials are conserved charges on this roof. A finite
Gibbs inequality makes the ordinary edge-corrected bound valid for all
word distributions, including alternatives outside the exponential family. -/
theorem finite_edge_ceiling {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i) (mass : (∑ i,p i) = ∑ i,q i) :
    -(∑ i,p i*Real.log (p i)) + (∑ i,p i*Real.log (q i)) ≤ 0 := by
  have each : ∀ i, p i-q i ≤ p i*(Real.log (p i)-Real.log (q i)) := by
    intro i
    by_cases z : p i=0
    · simp [z,(hq i).le]
    · have pos := lt_of_le_of_ne (hp i) (Ne.symm z)
      have h := mul_le_mul_of_nonneg_left
        (Real.log_le_sub_one_of_pos (div_pos (hq i) pos)) (hp i)
      have prod : p i*(q i/p i-1)=q i-p i := by field_simp [z]
      rw [Real.log_div (hq i).ne' z,prod] at h
      nlinarith only [h]
  have h := Finset.sum_le_sum (fun i (_ : i ∈ Finset.univ) => each i)
  rw [Finset.sum_sub_distrib,mass,sub_self] at h
  simp only [mul_sub,Finset.sum_sub_distrib] at h
  linarith

end MamenasVisser.EqualArea
assert_no_sorry MamenasVisser.EqualArea.cap_pair
assert_no_sorry MamenasVisser.EqualArea.no_area_volume_function
assert_no_sorry MamenasVisser.EqualArea.no_intrinsic_function
assert_no_sorry MamenasVisser.EqualArea.observable_error_floor
assert_no_sorry MamenasVisser.EqualArea.all_outward_offsets
assert_no_sorry MamenasVisser.EqualArea.work_ceiling
assert_no_sorry MamenasVisser.EqualArea.parallel_polynomial
assert_no_sorry MamenasVisser.EqualArea.finite_edge_ceiling
assert_no_sorry OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
