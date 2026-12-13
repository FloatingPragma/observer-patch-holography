import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The lower moves from rim site 0 to site 2 or a rotation of that route. The
leaves retain their stocks and field readings. Physical geometry, stress
localization and a common modular calibration are hypotheses of the test. -/

namespace ReciprocalSeam.Row02.Diamond

noncomputable section

structure Rim where
  s0 : ℝ
  s1 : ℝ
  s2 : ℝ
  s3 : ℝ
  s4 : ℝ
  s5 : ℝ

/-- Work in the /36 convention, assigning each rim link to its midpoint. -/
def work (w e : Rim) : ℝ :=
  (w.s0 * e.s0^2 + w.s1 * e.s1^2 + w.s2 * e.s2^2 +
   w.s3 * e.s3^2 + w.s4 * e.s4^2 + w.s5 * e.s5^2) / 36

/-- On a unit hexagon write the affine part of a weight as
    2a x + (2b/√3) y. The weight changes by b−3a between sites 0 and 2.
    For an enclosing flat diamond the quadratic radial term is constant
    separately on the six sites and on the six midpoints. The latter
    constant is included in k. No clipping at the boundary is allowed. -/
def midpoints (k a b : ℝ) : Rim :=
  ⟨k+(3*a+b)/2, k+b, k+(-3*a+b)/2, k-(3*a+b)/2, k-b, k+(3*a-b)/2⟩

/-- Final minus initial weighted field work for the two stationary records. -/
def field024 (w : Rim) : ℝ :=
  work w ⟨1,1,-1,-1,0,0⟩ - work w ⟨-1,-1,0,0,1,1⟩

def field135 (w : Rim) : ℝ :=
  work w ⟨1/2,3/2,-3/2,-1/2,-1/2,1/2⟩ - work w ⟨-3/2,-1/2,-1/2,1/2,1/2,3/2⟩

def field012 (w : Rim) : ℝ :=
  work w ⟨1/2,3/2,-1/2,-1/2,-1/2,-1/2⟩ - work w ⟨-3/2,-1/2,1/2,1/2,1/2,1/2⟩

/-- Rotate all site labels forward by one against the same six coefficients. -/
def turn (w : Rim) : Rim := ⟨w.s1,w.s2,w.s3,w.s4,w.s5,w.s0⟩

def X (w : Rim) : ℝ := field012 w - field024 w
def Z (w : Rim) : ℝ := field135 w - field024 w

theorem coefficients (w : Rim) :
    X w = (-2*w.s0 + 2*w.s1 - w.s2 - w.s3 + w.s4 + w.s5)/36 ∧
    Z w = (-2*w.s0 + 2*w.s1 + w.s2 - w.s3 + w.s4 - w.s5)/36 := by
  constructor <;> simp only [X, Z, field012, field024, field135, work] <;> ring

/-- Predict the held supplier contrast with no geometric restriction on w. -/
theorem rotated_contrasts (w : Rim) :
    Z w = X (turn (turn w)) + 2 * X (turn (turn (turn w))) +
      X (turn (turn (turn (turn w)))) := by
  rw [(coefficients _).2, (coefficients _).1, (coefficients _).1, (coefficients _).1]
  unfold turn
  ring

/-- Each of the two measured changes is within ε of its ideal value.
    Only their ideal difference is specified, allowing a common offset. -/
def pairWithin (u v target ε : ℝ) : Prop :=
  ∃ a b : ℝ, a-b = target ∧ |u-a| ≤ ε ∧ |v-b| ≤ ε

private theorem pair_error {u v target ε : ℝ} (h : pairWithin u v target ε) :
    |u-v-target| ≤ 2*ε := by
  obtain ⟨a,b,rfl,ha,hb⟩ := h
  rw [abs_le] at ha hb ⊢
  constructor <;> linarith

/-- Eight measured changes enter with absolute coefficients summing to ten.
    No independence assumption is needed. -/
theorem rotated_error (w : Rim) (a b c d e f g h ε : ℝ)
    (hz : pairWithin a b (Z w) ε)
    (h2 : pairWithin c d (X (turn (turn w))) ε)
    (h3 : pairWithin e f (X (turn (turn (turn w)))) ε)
    (h4 : pairWithin g h (X (turn (turn (turn (turn w))))) ε) :
    |(a-b) - ((c-d) + 2*(e-f) + (g-h))| ≤ 10*ε := by
  have p := abs_le.mp (pair_error hz)
  have q := abs_le.mp (pair_error h2)
  have r := abs_le.mp (pair_error h3)
  have s := abs_le.mp (pair_error h4)
  rw [rotated_contrasts] at p
  apply abs_le.mpr
  constructor <;> linarith

theorem moments (k a b : ℝ) :
    field024 (midpoints k a b) = (b-3*a)/24 ∧
    field135 (midpoints k a b) = (b-3*a)/12 := by
  constructor <;> simp only [field024, field135, work, midpoints] <;> ring

/-- Each input is a difference within a fixed supplier arrangement. The
    conditional conversion assumes cancellation of every unchanged term
    including the centre. β includes the modular and physical unit factors. -/
theorem held_difference (k a b β m x y : ℝ)
    (first : x = β * ((b-3*a)*m + field024 (midpoints k a b)))
    (held : y = β * ((b-3*a)*m + field135 (midpoints k a b))) :
    y-x = β*(b-3*a)/24 := by
  rw [first, held, (moments k a b).1, (moments k a b).2]
  ring

/-- A nonzero calibrated response uniquely fixes the extra local price
    relative to the replacement stock. The other supplier is held out. -/
theorem recover (k a b β m x : ℝ) (gain : β*(b-3*a) ≠ 0)
    (first : x = β * ((b-3*a)*m + field024 (midpoints k a b))) :
    m = x/(β*(b-3*a)) - 1/24 := by
  rw [first, (moments k a b).1, eq_sub_iff_add_eq, eq_div_iff gain]
  ring

/-- The absolute error in the recovered price with a fixed gain. -/
theorem sensitivity (k a b β m x δ : ℝ) (gain : β*(b-3*a) ≠ 0)
    (first : x = β * ((b-3*a)*m + field024 (midpoints k a b)) + δ) :
    |x/(β*(b-3*a)) - 1/24 - m| = |δ| / |β*(b-3*a)| := by
  rw [first, add_div, add_sub_right_comm, ← recover k a b β m _ gain rfl]
  rw [← abs_div]
  congr 1
  ring

end
end ReciprocalSeam.Row02.Diamond
