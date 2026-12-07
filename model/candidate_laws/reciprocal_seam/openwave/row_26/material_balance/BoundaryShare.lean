import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.MaterialBalance

/-- A conserved material contrast fixes a withheld source reading from a
local guide energy and the energy of their common material contact. -/
theorem held_source {initial source guide contact : ℝ}
    (conserved : source + guide + contact = initial) :
    source = initial - guide - contact := by linarith

/-- Giving a fixed share of the measured contact to the guide gives a
convex interpolation between the two possible whole-contact assignments. -/
theorem guide_bounds {guide contact share lo hi : ℝ}
    (share_bounds : 0 ≤ share ∧ share ≤ 1)
    (bare : lo ≤ guide ∧ guide ≤ hi)
    (whole : lo ≤ guide + contact ∧ guide + contact ≤ hi) :
    lo ≤ guide + share * contact ∧ guide + share * contact ≤ hi := by
  obtain ⟨h₀, h₁⟩ := share_bounds
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr bare.1),
                mul_nonneg h₀ (sub_nonneg.mpr whole.1)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr bare.2),
                mul_nonneg h₀ (sub_nonneg.mpr whole.2)]

/-- A contact with exponential strain response has the same zero-strain
energy as a rigid one and a different infinitesimal clamped-state work. -/
theorem rigid_or_responsive (a b : ℝ) :
    (a + Real.exp 0 * b = a + b) ∧
    HasDerivAt (fun s : ℝ => a + Real.exp s * b) b 0 ∧
    HasDerivAt (fun _ : ℝ => a + b) 0 0 := by
  refine ⟨by simp, ?_, hasDerivAt_const _ _⟩
  simpa using (((Real.hasDerivAt_exp 0).mul_const b).const_add a)

assert_no_sorry rigid_or_responsive
assert_no_sorry held_source
assert_no_sorry guide_bounds
end OPH.ReciprocalSeam.MaterialBalance
