import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Static redshift test in optical coordinates. Inputs are positive clock
    readings in common marker units. Membership in that class is a premise. -/
namespace V5Common.Redshift

/-- For a radius-one grid use S=sinh(step) and C=cosh(step).
    The odd component B of the profile changes with the optical origin. -/
theorem eliminate {A B C S : ℝ} (hA : 0 < A) (unit : C^2-S^2=1) :
    ((A*C-B*S)+(A*C+B*S))/(2*A)=C ∧
    (A*C-B*S)*(A*C+B*S)-A^2 = (A^2-B^2)*S^2 ∧
    A*(2*C^2-1)+B*(2*C*S)=2*C*(A*C+B*S)-A := by
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    ring
  · have h := congrArg (fun x : ℝ => A^2*x) unit
    dsimp at h
    linarith
  · ring

/-- A finite displaced centre requires |B| < A. -/
theorem reconstruct {A l r C S : ℝ} (hS : 0 < S) (unit : C^2-S^2=1)
    (sum : l+r=2*A*C) (det : A^2 < l*r) :
    ∃ B : ℝ, B^2 < A^2 ∧ l=A*C-B*S ∧ r=A*C+B*S := by
  refine ⟨(r-l)/(2*S),?_,?_,?_⟩
  · have h := congrArg (fun x : ℝ => A^2*x) unit
    have g := congrArg (fun x : ℝ => x^2) sum
    dsimp at h g
    field_simp
    linarith
  · field_simp
    linarith
  · field_simp
    linarith

/-- R bounds the cosmological stretch below. K is an allowed spread in
    marker standards. ε bounds the relative sender interval error. -/
theorem relative_error {R K ε : ℝ} (hr : 0 < R) (hk : 0 < K)
    (span : R*(1-ε) ≤ K*(1+ε)) :
    (R-K)/(R+K) ≤ ε := by
  apply (div_le_iff₀ (by linarith : 0 < R+K)).2
  linarith

end V5Common.Redshift
