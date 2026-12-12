import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Single real mode, h = 1/3 and κ = 18.  Electric circulation writes have
the Weyl cocycle −vb/36.  Amplitudes on orthogonal modes add in the phase.
The realization by exchange appointments is checked separately. -/
namespace ReciprocalSeam.Held.Loop
noncomputable section
set_option autoImplicit false

structure Reading where
  z : ℝ
  b : ℝ
  phase : ℝ

def step (l : ℝ) (r : Reading) : Reading :=
  let b := r.b - l*r.z/3
  ⟨r.z + b/3,b,r.phase⟩

def kick (v : ℝ) (r : Reading) : Reading :=
  ⟨r.z + v,r.b,r.phase - v*r.b/36⟩

def work (l : ℝ) (r : Reading) : ℝ :=
  (l*r.z^2 + r.b^2 - l*r.z*r.b/3)/108

theorem free_work (l : ℝ) (r : Reading) : work l (step l r) = work l r := by
  unfold work step
  dsimp
  ring

def hold (l F : ℝ) : ℕ → Reading → Reading
  | 0, r => r
  | n+1, r => kick (-F) (step l (hold l F n r))

theorem held (l F a : ℝ) (n : ℕ) :
    hold l F n ⟨0,3*F,a⟩ = ⟨0,3*F,a+n*work l ⟨0,3*F,a⟩⟩ := by
  induction n with
  | zero => simp [hold]
  | succ n ih =>
    rw [hold, ih]
    simp only [kick, step, work, Nat.cast_add, Nat.cast_one, Reading.mk.injEq]
    exact ⟨by ring, by ring, by ring⟩

def prepare (l f : ℝ) : Reading :=
  kick (9*f-l*f) (step l (kick (-9*f) ⟨0,0,0⟩))

theorem prepared (l f : ℝ) :
    prepare l f = ⟨0,3*(l*f),-(9*f-l*f)*(l*f)/12⟩ := by
  simp only [prepare, kick, step, Reading.mk.injEq]
  exact ⟨by ring, by ring, by ring⟩

theorem closed (l f : ℝ) (n : ℕ) :
    kick (-9*f) (step l (kick (9*f) (hold l (l*f) n (prepare l f)))) =
      ⟨0,0,(n+1)*(l*f)^2/12 - 18*f*(l*f)/12⟩ := by
  rw [prepared, held]
  simp only [kick, step, work, Reading.mk.injEq]
  exact ⟨by ring, by ring, by ring⟩

/-- Relative phase of the magnetic shear and the controller on a shifted
quadrature b+3F against the unshifted free step. -/
theorem shear_and_controller (F b : ℝ) :
    -((b+3*F)^2-b^2)/108 + F*(b+3*F)/18 = F^2/12 := by ring

assert_no_sorry free_work
assert_no_sorry held
assert_no_sorry prepared
assert_no_sorry closed
assert_no_sorry shear_and_controller
end
end ReciprocalSeam.Held.Loop
