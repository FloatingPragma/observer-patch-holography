import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Tactic

namespace ReciprocalSeam.CollectiveFieldControl

variable {E B R : Type*} [AddCommGroup E] [AddCommGroup B] [AddCommGroup R]

/-- The curl and the return kick include the commissioned step size. -/
def step (curl : E →+ B) (kick : B →+ E) (field : E × B) : E × B :=
  (field.1 + kick (field.2 - curl field.1), field.2 - curl field.1)

def offset (g : E) (field : E × B) : E × B := (field.1 + g, field.2)

theorem offset_step (curl : E →+ B) (kick : B →+ E) {g : E} (hg : curl g = 0)
    (field : E × B) :
    step curl kick (offset g field) = offset g (step curl kick field) := by
  rcases field with ⟨e,b⟩
  simp [step, offset, map_add, hg, add_right_comm]

/-- All future magnetic records agree, and every electric offset stays fixed. -/
theorem offset_all_lags (curl : E →+ B) (kick : B →+ E) {g : E} (hg : curl g = 0)
    (field : E × B) (n : ℕ) :
    (step curl kick)^[n] (offset g field) = offset g ((step curl kick)^[n] field) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih, offset_step curl kick hg]

/-- At a fixed comparison current, work is affine in the pre-stroke electric
    and magnetic readings. Its temporal change is blind to a static offset. -/
theorem same_meter_change (readE : E →+ R) (readB : B →+ R) (zero : R)
    (g : E) (first last : E × B) :
    (readE (offset g last).1 + readB (offset g last).2 + zero) -
    (readE (offset g first).1 + readB (offset g first).2 + zero) =
    (readE last.1 + readB last.2 + zero) - (readE first.1 + readB first.2 + zero) := by
  simp only [offset, map_add]
  abel

/-- Keep a fixed collective matter pointer A while the field words alone evolve
    by pullback u. The complete joint comparison with a field pointer P reduces
    to P on the original field matrix conditioned by A. Matter need not factor
    from the field, and the indices may enumerate multiple matter owners. -/
theorem conditioned_joint_read {M F : Type*} [Fintype M] [Fintype F]
    (u : F → F) (A : M → M → ℂ) (P : F → F → ℂ)
    (rho : M → F → M → F → ℂ) :
    (∑ f : F, ∑ g : F, ∑ x : M, ∑ y : M,
      P f g * A x y * rho x (u f) y (u g)) =
    ∑ f : F, ∑ g : F, P f g * (∑ x : M, ∑ y : M, A x y * rho x (u f) y (u g)) := by
  simp only [Finset.mul_sum, mul_assoc]

end ReciprocalSeam.CollectiveFieldControl
