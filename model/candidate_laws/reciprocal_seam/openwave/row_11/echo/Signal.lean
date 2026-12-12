import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Finite implications for the two charged circuits. Angles use E-shifts in
thirds of the elementary charge. The field factor, the coherent analyser
and any mass-shell hypotheses have to be justified separately.
-/
namespace ReciprocalSeam.Circuit

open Finset

noncomputable def shear (h k x : ℝ) := -h * x^2 / (2*k)

/-- A single link's contribution is independent of opening flux. -/
theorem rectangle (h k x a b : ℝ) :
    (shear h k (x+a) - shear h k (x+a+b)) -
    (shear h k x - shear h k (x+b)) = h * (a*b) / k := by
  unfold shear
  rw [show (2:ℝ)*k = k*2 by ring]
  simp only [div_eq_mul_inv]
  ring

theorem shared_link : (1/3 : ℝ) * (3 * (-4)) / 18 = -2/9 := by norm_num

variable {ι : Type} [Fintype ι]

/-- Real part of the expectation of a real matrix on x + i y. -/
noncomputable def reading (A : ι → ι → ℝ) (x y : ι → ℝ) : ℝ :=
  ∑ j, ∑ l, A j l * (x j * x l + y j * y l)

/-- Conjugate tags agree on every real effect, including the projectors
of any real symmetric work meter. No cyclic symmetry of A is assumed. -/
theorem conjugate (A : ι → ι → ℝ) (x y : ι → ℝ) :
    reading A x y = reading A x (fun j => -y j) := by
  simp [reading]

/-- If the local energy gain is the same at one common nonzero impulse,
the two rest energies must agree on a common positive mass shell. -/
theorem same_gain {X g r s : ℝ} (nonzero : 0 < g)
    (hr : X = g^2 + 2*g*r) (hs : X = g^2 + 2*g*s) : r = s := by
  apply (mul_left_cancel₀ (show (2:ℝ)*g ≠ 0 by linarith))
  linarith

/-- Two impulse settings eliminate the unknown rest and both impulse scales. -/
theorem gains {a b r X Y m : ℝ} (ha : X = a^2 + 2*a*r)
    (hb : Y = b^2 + 2*b*r) (h : b = m*a) :
    Y = m*X + b*(b-a) := by
  rw [ha, hb, h]
  ring

/-- Proportional momentum responses of unequal amplitude cannot both
come from the same two impulses. No calibration of momentum is required. -/
theorem parallel {x y r s X Y m : ℝ}
    (first : X = x^2 + 2*x*r) (second : Y = (m*x)^2 + 2*(m*x)*r)
    (other : X = y^2 + 2*y*s) (last : Y = (m*y)^2 + 2*(m*y)*s)
    (hx : 0 < x) (hy : x < y) (hm : 1 < m) : False := by
  have e := gains (m:=m) first second rfl
  have f := gains (m:=m) other last rfl
  have pos := mul_pos (mul_pos (show 0 < m by linarith) (sub_pos.mpr hm))
    (mul_pos (sub_pos.mpr hy) (show 0 < y+x by linarith))
  linarith

end ReciprocalSeam.Circuit
