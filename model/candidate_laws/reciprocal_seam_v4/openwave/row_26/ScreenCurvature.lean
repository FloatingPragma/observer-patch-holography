import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Squared chords on one rest section. The geodesic expansion is an input,
as are the blank offsets and the physical calibration of each chord. -/

namespace ReciprocalSeam.ScreenCurvature
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Arguments are the six squared ranges, or their six slopes.
The last station z is p for L and h for J. -/
def L (ox oy oz xy xz yz : ℝ) := ox + oy - oz - xy + xz + yz

def J (ox oy oz xy xz yz : ℝ) := 4*(ox + oy + 2*oz) - xy - 2*(xz + yz)

def euclidean (C : ℝ → ℝ → ℝ → ℝ → ℝ → ℝ → ℝ) (x y z : E) :=
  C (‖x‖^2) (‖y‖^2) (‖z‖^2) (‖x-y‖^2) (‖x-z‖^2) (‖y-z‖^2)

theorem closure_L (x y p : E) : euclidean L x y p = ‖x+y-p‖^2 := by
  simp only [euclidean, L, ← real_inner_self_eq_norm_sq, inner_sub_left, inner_sub_right,
    inner_add_left, inner_add_right, real_inner_comm]
  ring

theorem closure_J (x y h : E) : euclidean J x y h = ‖x+y+h+h‖^2 := by
  simp only [euclidean, J, ← real_inner_self_eq_norm_sq, inner_sub_left, inner_sub_right,
    inner_add_left, inner_add_right, real_inner_comm]
  ring

/-- Coordinates are relative to O, which may itself move. Only the two
contrasts need two-sided derivatives at the blank. -/
theorem drift {x y p h : ℝ → E} (hp : p 0 = x 0 + y 0)
    (hh : h 0 = (-(1/2 : ℝ)) • (x 0 + y 0)) {l j : ℝ}
    (dl : HasDerivAt (fun t => euclidean L (x t) (y t) (p t)) l 0)
    (dj : HasDerivAt (fun t => euclidean J (x t) (y t) (h t)) j 0) :
    l = 0 ∧ j = 0 := by
  have hm : x 0 + y 0 + h 0 + h 0 = 0 := by
    rw [hh, add_assoc, ← add_smul, show -(1/2 : ℝ) + -(1/2) = -1 by ring,
      neg_one_smul, add_neg_cancel]
  have ml : IsLocalMin (fun t => euclidean L (x t) (y t) (p t)) 0 := by
    apply Filter.Eventually.of_forall
    intro t
    change euclidean L _ _ _ ≤ euclidean L _ _ _
    rw [closure_L, hp, sub_self, norm_zero, closure_L]
    simp
  have mj : IsLocalMin (fun t => euclidean J (x t) (y t) (h t)) 0 := by
    apply Filter.Eventually.of_forall
    intro t
    change euclidean J _ _ _ ≤ euclidean J _ _ _
    rw [closure_J, hm, norm_zero, closure_J]
    simp
  exact ⟨ml.hasDerivAt_eq_zero dl, mj.hasDerivAt_eq_zero dj⟩

variable {V : Type*} [AddCommGroup V] [Module ℝ V]
  (w : E →ₗ[ℝ] E →ₗ[ℝ] V) (Q : V → ℝ)

/-- Section term on the scaled wedge. For the three-dimensional survey
w is the cross product and Q is the variation of the curvature form. -/
theorem same_plane (alt : ∀ u, w u u = 0)
    (quad : ∀ (a : ℝ) v, Q (a • v) = a^2 * Q v) (x y : E) (a : ℝ) :
    Q (w x (a • (x+y))) = a^2 * Q (w x y) ∧
    Q (w y (a • (x+y))) = a^2 * Q (w x y) := by
  have hs := alt (y+x)
  simp only [map_add, LinearMap.add_apply, alt, zero_add, add_zero] at hs
  have hy : w y x = -w x y := eq_neg_of_add_eq_zero_left (by rw [add_comm, hs])
  have even : Q (-w x y) = Q (w x y) := by
    simpa using quad (-1) (w x y)
  simp only [map_smul, map_add, alt, zero_add, add_zero, quad, hy, even, and_self]

/-- Leading change of a squared geodesic chord beyond its Euclidean part.
Both blank normal coordinates are in units of r. -/
def chord (r : ℝ) (x y : E) := -(r^4) * Q (w x y) / 3

/-- The supplied chord laws aggregate the six edge slopes per contrast.
Radial chords have zero curvature contribution. eL and eJ collect the
remainder terms. The Euclidean parts may involve any station velocities. -/
theorem response (alt : ∀ u, w u u = 0)
    (quad : ∀ (a : ℝ) v, Q (a • v) = a^2 * Q v)
    {x y p h : ℝ → E} (hp : p 0 = x 0 + y 0)
    (hh : h 0 = (-(1/2 : ℝ)) • (x 0 + y 0))
    {l j r dL dJ eL eJ : ℝ}
    (dl : HasDerivAt (fun t => euclidean L (x t) (y t) (p t)) l 0)
    (dj : HasDerivAt (fun t => euclidean J (x t) (y t) (h t)) j 0)
    (geoL : dL = l + L 0 0 0 (chord w Q r (x 0) (y 0))
      (chord w Q r (x 0) (p 0)) (chord w Q r (y 0) (p 0)) + eL)
    (geoJ : dJ = j + J 0 0 0 (chord w Q r (x 0) (y 0))
      (chord w Q r (x 0) (h 0)) (chord w Q r (y 0) (h 0)) + eJ) :
    dL = -(r^4) * Q (w (x 0) (y 0)) / 3 + eL ∧
    dJ = 2*r^4 * Q (w (x 0) (y 0)) / 3 + eJ := by
  obtain ⟨hl, hj⟩ := drift hp hh dl dj
  have near := same_plane w Q alt quad (x 0) (y 0) 1
  rw [one_smul] at near
  have far := same_plane w Q alt quad (x 0) (y 0) (-(1/2))
  rw [geoL, geoJ, hl, hj, hp, hh]
  simp only [L, J, chord, near.1, near.2, far.1, far.2]
  constructor <;> ring

assert_no_sorry closure_L
assert_no_sorry closure_J
assert_no_sorry drift
assert_no_sorry same_plane
assert_no_sorry response

end
end ReciprocalSeam.ScreenCurvature
