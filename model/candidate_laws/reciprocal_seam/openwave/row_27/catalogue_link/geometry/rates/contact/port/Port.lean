import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Use any finite history ring, for example real polynomials modulo
z^N with the unit delay z. T and the two readouts act on histories. -/
namespace ReciprocalSeam.SingleFace
set_option autoImplicit false

variable {R V : Type} [CommRing R] [AddCommGroup V] [Module R V]

/-- Repeatedly pass a unit signal through the undriven exterior. -/
def response (T : V →ₗ[R] V) (c : V) (z : R) : ℕ → V
  | 0 => 0
  | n+1 => c + z • T (response T c z n)

/-- The initial truncation error vanishes after enough delays. -/
theorem expand (T : V →ₗ[R] V) (c y : V) (z u : R)
    (step : y = u • c + z • T y) (n : ℕ) :
    ∃ e : V, y = u • response T c z n + (z^n) • e := by
  induction n with
  | zero => exact ⟨y, by simp [response]⟩
  | succ n ih =>
    obtain ⟨e, he⟩ := ih
    refine ⟨T e, step.trans ?_⟩
    rw [he, map_add, map_smul, map_smul, smul_add, response, smul_add,
        smul_smul, smul_smul, smul_smul, pow_succ', mul_comm u z, add_assoc]

theorem factor (T : V →ₗ[R] V) (c y : V) (z u : R) (n : ℕ)
    (stop : z ^ n = 0) (step : y = u • c + z • T y) :
    y = u • response T c z n := by
  obtain ⟨e, h⟩ := expand T c y z u step n
  rwa [stop, zero_smul, add_zero] at h

/-- Neither source need depend linearly on a pilot. No leading arrival,
nonzero coefficient or division is needed. -/
theorem two_readers (T : V →ₗ[R] V) (c a b : V) (z u v : R)
    (n : ℕ) (stop : z ^ n = 0)
    (first : a = u • c + z • T a) (second : b = v • c + z • T b)
    (i j : V →ₗ[R] R) :
    i a * j b - j a * i b = 0 := by
  rw [factor T c a z u n stop first, factor T c b z v n stop second]
  simp only [map_smul, smul_eq_mul]
  ring

assert_no_sorry expand
assert_no_sorry factor
assert_no_sorry two_readers
end ReciprocalSeam.SingleFace

namespace ReciprocalSeam.SingleFace
set_option autoImplicit false

/-- Exterior staggered update, one component. k is the exterior stiffness
term including h². c is the shared incidence and u the new drive scalar. -/
theorem eliminate {R : Type} [CommRing R] (prev now after p q k c u : R)
    (old : now = prev + p) (flux : q = p - k + c*u)
    (step : after = now + q) :
    after = 2*now-prev-k+c*u := by
  rw [step, flux, old]
  ring

/-- If the first change is eta times the shared column and another slot
has zero incidence there, its next reading is independent of the drive. -/
theorem next_slot {R : Type} [CommRing R] (y eta w u : R)
    (step : y = 2*0-0-w*eta+0*u) : y = -w*eta := by
  rw [step]
  ring

assert_no_sorry eliminate
assert_no_sorry next_slot
end ReciprocalSeam.SingleFace
