import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Spherical null contractions and the two-shell calibration.
The passage from optical data to contractions, the common constant from
Bianchi and the spherical mass and release identities are hypotheses.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/NullShell.lean -/

namespace ReciprocalSeam.NullShell

/-- In an orthonormal frame with signature (-+++), u is the radial
direction cosine. Spherical symmetry gives equal angular entries D. -/
def contraction (A B C D u : ℝ) : ℝ :=
  A + 2*B*u + C*u^2 + D*(1-u^2)

/-- Two radial rays and one transverse ray leave only a metric multiple. -/
theorem three_rays {A B C D : ℝ}
    (outward : contraction A B C D 1 = 0)
    (inward : contraction A B C D (-1) = 0)
    (transverse : contraction A B C D 0 = 0) :
    B = 0 ∧ C = -A ∧ D = -A := by
  unfold contraction at *
  refine ⟨?_, ?_, ?_⟩
  · linear_combination 1/4 * outward - 1/4 * inward
  · linear_combination 1/2 * outward + 1/2 * inward
  · linear_combination transverse

/-- No extra direction can detect the remaining multiple c. -/
theorem blind (c u : ℝ) : contraction (-c) 0 c c u = 0 := by
  unfold contraction
  ring

/-- The two means of r³ must differ. Both surveys use the same source
calibration and the same constants μ and c on the connected exterior. -/
theorem two_shells {x y μ c target : ℝ} (distinct : x ≠ y)
    (inner : μ - c*x/6 = target) (outer : μ - c*y/6 = target) :
    c = 0 ∧ μ = target := by
  have h : c * (x-y) = 0 := by
    linear_combination 6 * outer - 6 * inner
  have hc := (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr distinct)
  exact ⟨hc, by simpa [hc] using inner⟩

/-- D here is the instantaneous release coefficient, distinct from the
angular tensor component in three_rays. The implication holds at every
radius covered by the assumed spherical identities. -/
theorem release {x y μ c r E η m D : ℝ} (_hη : 0 < η) (distinct : x ≠ y)
    (inner : μ - c*x/6 = E/(4*η)) (outer : μ - c*y/6 = E/(4*η))
    (mass : m = μ - c*r^3/6) (response : D = m + c*r^3/2) :
    c = 0 ∧ D = E/(4*η) := by
  obtain ⟨hc, hμ⟩ := two_shells distinct inner outer
  exact ⟨hc, by simp [response, mass, hc, hμ]⟩

open scoped Topology

/-- A radial profile on a neighbourhood at one instant suffices here.
Only the sum of the opposed readings is used. Both γ = s = 1 and
nonzero opposite timelike tilts are allowed. No Bianchi input is used. -/
theorem opposed {m : ℝ → ℝ} {r E η dm A B C D γ s P Q : ℝ}
    (hr : 0 < r) (_hη : 0 < η) (hs : s ≠ 0)
    (profile : m =ᶠ[𝓝 r] (fun _ => E/(4*η))) (gradient : HasDerivAt m dm r)
    (density : 2*dm = r^2*A)
    (outward : P = γ^2*A + 2*γ*s*B + s^2*C)
    (inward : Q = γ^2*A - 2*γ*s*B + s^2*C)
    (cancel : P + Q = 0) (response : D = m r + r^3*C/2) :
    dm = 0 ∧ A = 0 ∧ C = 0 ∧ D = E/(4*η) := by
  have hd : dm = 0 := gradient.unique
    ((hasDerivAt_const r (E/(4*η))).congr_of_eventuallyEq profile)
  have ha : A = 0 := by
    apply (mul_eq_zero.mp (show r^2*A = 0 by rw [← density, hd, mul_zero])).resolve_left
    exact pow_ne_zero _ hr.ne'
  have hc : C = 0 := by
    have h : s^2*C = 0 := by
      linear_combination (cancel - outward - inward)/2 - γ^2 * ha
    exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero _ hs)
  have value : m r = E/(4*η) := profile.eq_of_nhds
  exact ⟨hd, ha, hc, by simp [response, value, hc]⟩

assert_no_sorry three_rays
assert_no_sorry blind
assert_no_sorry two_shells
assert_no_sorry release
assert_no_sorry opposed

end ReciprocalSeam.NullShell
