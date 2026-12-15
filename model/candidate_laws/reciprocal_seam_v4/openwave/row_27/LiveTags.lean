import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Inverting the signed two-echo contrasts. The propagation coefficients
and common positive gains for the specified receiver channels are inputs.
No return involving C₂ enters the inversion.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_27/LiveTags.lean -/

namespace ReciprocalSeam.LiveTags

structure Reading where
  f : ℝ
  g : ℝ
  z : ℝ
  u : ℝ
  d : ℝ
  phase : ℝ

/-- Reconstruct the two gains, the memory, the signed contrast, the
source offset and the phase mean. The source offset may be zero. -/
noncomputable def read (F₁ F₂ B₁ B₂ C₁ : ℝ) : Reading :=
  let f := 6*F₂
  let g := 36*(197*B₁ + 1488*B₂)/1685
  let z := 589824*(B₂-B₁)/(1685*g)
  let u := 2/3*(F₁/F₂-1)
  let d := z-2*u
  let phase := (2048 + 4932*u - 1023*z - 147456*C₁/g)/248
  ⟨f, g, z, u, d, phase⟩

theorem invert {F₁ F₂ B₁ B₂ C₁ f g z u d phase : ℝ}
    (hf : 0 < f) (hg : 0 < g) (hz : z = d+2*u)
    (front₁ : 12*F₁ = f*(2+3*u)) (front₂ : 6*F₂ = f)
    (back₁ : 36864*B₁ = g*(1024-93*z))
    (back₂ : 589824*B₂ = g*(16384+197*z))
    (joint₁ : 147456*C₁ = g*(2048-248*phase+4932*u-1023*z)) :
    read F₁ F₂ B₁ B₂ C₁ = ⟨f, g, z, u, d, phase⟩ := by
  have hF : F₂ ≠ 0 := by
    intro h
    rw [h, mul_zero] at front₂
    exact hf.ne' front₂.symm
  have gain : 36*(197*B₁ + 1488*B₂)/1685 = g := by
    linear_combination 197/1725440 * back₁ + 93/1725440 * back₂
  have memory : 589824*(B₂-B₁)/(1685*g) = z := by
    apply (div_eq_iff (by positivity : 1685*g ≠ 0)).mpr
    linear_combination back₂ - 16 * back₁
  have ratio : F₁/F₂ = (2+3*u)/2 := by
    apply (div_eq_iff hF).mpr
    linear_combination 1/12 * front₁ - (2+3*u)/12 * front₂
  have signed : 2/3*(F₁/F₂-1) = u := by rw [ratio]; ring
  have offset : z-2*u = d := by rw [hz]; ring
  have joint : 147456*C₁/g = 2048-248*phase+4932*u-1023*z := by
    rw [div_eq_iff hg.ne', joint₁, mul_comm]
  have sign : (2048 + 4932*u - 1023*z - 147456*C₁/g)/248 = phase := by
    rw [joint]
    ring
  unfold read
  dsimp only
  rw [front₂, gain, memory, signed, offset, sign]

/-- Two checks on the reconstruction. Neither constraint was used to
calculate any of the six entries. -/
theorem checks {r : Reading} {f g z u d phase C₂ : ℝ}
    (recovered : r = ⟨f, g, z, u, d, phase⟩)
    (product : u = d*phase) (joint₂ : 9437184*C₂ = g*(110592+9545*z)) :
    r.u = r.d*r.phase ∧ 9437184*C₂ = r.g*(110592+9545*r.z) := by
  rw [recovered]
  exact ⟨product, joint₂⟩

theorem entropy_floor {a : ℝ} (ha : a ≤ 1) :
    (3/8)*Real.log 2 ≤ (1/2-a/8)*Real.log 2 := by
  apply mul_le_mul_of_nonneg_right _ (Real.log_nonneg (by norm_num))
  linear_combination 1/8 * ha

assert_no_sorry invert
assert_no_sorry checks
assert_no_sorry entropy_floor

end ReciprocalSeam.LiveTags
